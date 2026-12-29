//! Private database state and sample-write orchestration.
//!
//! Lifecycle and domain writers are child modules so connection/cache/report fields stay
//! private to this owner. Public entry points are exported through crate::db.

use anyhow::{Context, Result};
use duckdb::{params, Connection};
use std::collections::{BTreeMap, HashMap};
use std::path::Path;
use std::sync::Mutex;

use crate::database::annotations::{
    insert_annotation_batch,
    insert_contig_qualifiers, populate_annotated_types,
};
use crate::database::contigs::{
    insert_contig_sequences_with_offset, insert_contigs_with_offset,
};
use crate::database::metrics::{
    self, write_presences, write_misassembly, write_microdiversity,
    write_side_misassembly, write_topology,
};
use crate::database::metrics::{
    MisassemblyData, MicrodiversityData, SideMisassemblyData, TopologyData,
};
use crate::database::packaging::PackagingWriter;
use crate::database::reporting::{elapsed_ns, timed_start, BlobSize, CalculationSizeReport};
use crate::database::reporting::SampleWriteTimings;
use crate::types::{feature_name_to_id, ContigInfo, FeatureAnnotation, PackagingData, PresenceData};


mod blobs;
mod gc;
pub(crate) mod mags;
mod lifecycle;
mod drop_empty;
mod metadata;
mod repeats;

pub use repeats::{parse_autoblast_file, RepeatsData};

#[cfg(test)]
mod tests;

fn build_contig_length_cache(conn: &Connection) -> HashMap<i64, i32> {
    let mut map = HashMap::new();
    if let Ok(mut stmt) = conn.prepare("SELECT Contig_id, Contig_length FROM Contig") {
        if let Ok(rows) = stmt.query_map([], |row| Ok((row.get::<_, i64>(0)?, row.get::<_, i32>(1)?))) {
            for row in rows.flatten() {
                map.insert(row.0, row.1);
            }
        }
    }
    map
}

fn build_terminase_cache(conn: &Connection) -> HashMap<i64, Vec<(i32, i32)>> {
    let mut map: HashMap<i64, Vec<(i32, i32)>> = HashMap::new();
    let sql = r#"
        SELECT ca."Contig_id", ca."Start", ca."End"
        FROM Contig_annotation_core ca
        JOIN Annotation_qualifier aq ON aq.Annotation_id = ca.Annotation_id
        WHERE aq."Key" = 'product' AND aq."Value" LIKE '%terminase%'
    "#;
    if let Ok(mut stmt) = conn.prepare(sql) {
        if let Ok(rows) = stmt.query_map([], |row| {
            Ok((row.get::<_, i64>(0)?, row.get::<_, i32>(1)?, row.get::<_, i32>(2)?))
        }) {
            for row in rows.flatten() {
                map.entry(row.0).or_default().push((row.1, row.2));
            }
        }
    }
    map
}

/// Thread-safe database connection wrapper for sequential writes.
pub struct DbWriter {
    conn: Mutex<Connection>,
    size_report: Mutex<Option<CalculationSizeReport>>,
    has_bam: bool,
    /// True when the pipeline is running in MAG view; gates creation of MAG
    /// tables, per-MAG explicit views, and the inter-contig blast-hits table.
    is_mag_mode: bool,
    has_annotations: bool,
    contig_name_to_id: HashMap<String, i64>,
    contig_id_to_length: HashMap<i64, i32>,
    terminase_cache: HashMap<i64, Vec<(i32, i32)>>,
    pub(crate) fastq_stats: HashMap<String, crate::types::FastqStats>,
    sample_name_to_id: Mutex<HashMap<String, i64>>,
    next_sample_id: Mutex<i64>,
    next_packaging_id: Mutex<i64>,
    next_terminus_id: Mutex<i64>,
}

impl DbWriter {
    pub(crate) fn enable_size_report(&self, database: &Path) -> Result<bool> {
        let mut report = self.size_report.lock().map_err(|e| anyhow::anyhow!("{e}"))?;
        if report.is_some() { return Ok(false); }
        let initial = CalculationSizeReport::new(database);
        initial.write(false)?; *report = Some(initial); Ok(true)
    }
    fn flush_size_report(&self, complete: bool) -> Result<()> {
        if let Some(report) = self.size_report.lock().map_err(|e| anyhow::anyhow!("{e}"))?.as_ref() { report.write(complete)?; }
        Ok(())
    }
    fn record_blob_sizes(&self, table: &str, sizes: BTreeMap<String, BlobSize>) -> Result<()> {
        if let Some(report) = self.size_report.lock().map_err(|e| anyhow::anyhow!("{e}"))?.as_mut() {
            report.record_blobs(table, sizes);
        }
        Ok(())
    }
    pub(crate) fn record_import_sizes(&self, contigs: &[ContigInfo], annotations: &[FeatureAnnotation], qualifiers: &[(i64, HashMap<String, String>)]) -> Result<()> {
        let mut guard = self.size_report.lock().map_err(|e| anyhow::anyhow!("{e}"))?;
        if let Some(report) = guard.as_mut() {
            report.record_imports(contigs, annotations, qualifiers);
        }
        Ok(())
    }

    fn initialize_sample_states(conn:&Connection) -> Result<()> {
        conn.execute_batch("CREATE TABLE IF NOT EXISTS Sample_processing (Sample_id INTEGER PRIMARY KEY, State VARCHAR NOT NULL, Error VARCHAR);
            DELETE FROM Sample_processing WHERE Sample_id NOT IN (SELECT Sample_id FROM Sample);
            INSERT INTO Sample_processing SELECT Sample_id, 'complete', NULL FROM Sample ON CONFLICT DO NOTHING")?;
        Ok(())
    }
    pub(crate) fn sample_complete(&self,name:&str)->Result<()> {
        self.lock_conn()?.execute("UPDATE Sample_processing SET State='complete', Error=NULL WHERE State='processing' AND Sample_id=(SELECT Sample_id FROM Sample WHERE Sample_name=?)",params![name])
            .context("Marking sample complete")?;
        Ok(())
    }
    // After OOM, defer potentially large deletes to insert_sample on retry.
    pub(crate) fn mark_sample_failed(&self, name: &str, error: &str) -> Result<()> {
        self.lock_conn()?.execute(
            "UPDATE Sample_processing SET State='failed', Error=? WHERE State<>'complete'
             AND Sample_id=(SELECT Sample_id FROM Sample WHERE Sample_name=?)",
            params![error, name],
        )?;
        Ok(())
    }
    pub(crate) fn sample_failed(&self,name:&str,error:&str)->Result<()> {
        self.mark_sample_failed(name, error)?;
        let conn=self.lock_conn()?;
        let id={let mut stmt=conn.prepare("SELECT s.Sample_id FROM Sample s JOIN Sample_processing p USING(Sample_id) WHERE s.Sample_name=? AND p.State<>'complete'")?;let mut rows=stmt.query(params![name])?;match rows.next()? {Some(row)=>Some(row.get::<_,i64>(0)?),None=>None}};
        if let Some(id)=id {Self::clear_sample_payload(&conn,id)?;}
        Ok(())
    }
    /// Keep the parent Sample row/ID while clearing a retry's partial children.
    /// Each delete commits separately: a kill during cleanup remains retryable.
    fn clear_sample_payload(conn:&Connection,id:i64)->Result<()> {
        let exists=|table:&str| -> Result<bool> { Ok(conn.query_row("SELECT EXISTS(SELECT 1 FROM information_schema.tables WHERE table_name=?)",params![table],|r|r.get(0))?) };
        if exists("Phage_termini")? && exists("Phage_mechanisms")? {
            conn.execute("DELETE FROM Phage_termini WHERE Packaging_id IN (SELECT Packaging_id FROM Phage_mechanisms WHERE Sample_id=?)",params![id])?;
        }
        let mut stmt=conn.prepare("SELECT c.table_name FROM information_schema.columns c JOIN information_schema.tables t USING (table_catalog,table_schema,table_name) WHERE c.column_name='Sample_id' AND t.table_type='BASE TABLE' AND c.table_name NOT IN ('Sample','Sample_processing')")?;
        let tables=stmt.query_map([],|r|r.get::<_,String>(0))?.collect::<duckdb::Result<Vec<_>>>()?;
        drop(stmt);
        for table in tables {
            let quoted=table.replace('"', "\"\"");
            conn.execute(&format!("DELETE FROM \"{}\" WHERE Sample_id=?",quoted),params![id])?;
        }
        Ok(())
    }

    pub(crate) fn reset_reference_blast(&self)->Result<()> {
        let conn=self.lock_conn()?;
        conn.execute_batch("INSERT OR REPLACE INTO Database_metadata VALUES ('Blast_state','processing');
            DELETE FROM Database_metadata WHERE Key='Blast_parameters';
            DELETE FROM Contig_directRepeats; DELETE FROM Contig_invertedRepeats; DELETE FROM Contig_blast_hits")?;
        for feature in ["direct_repeat_count","inverted_repeat_count","direct_repeat_identity","inverted_repeat_identity","hit_count_within_mag","hit_identity_within_mag","hit_count","hit_identity"] {
            if let Some(id)=feature_name_to_id(feature) {
                conn.execute("DELETE FROM Contig_blob_chunk WHERE Feature_id=?",params![id])?;
                conn.execute("DELETE FROM Contig_blob WHERE Feature_id=?",params![id])?;
            }
        }
        Ok(())
    }
    pub(crate) fn update_duplication_from_database(&self)->Result<()> {
        let conn=self.lock_conn()?;
        let scale=crate::types::get_column_scale("Contig","Duplication_percentage");
        conn.execute("UPDATE Contig SET Duplication_percentage=0",[])?;
        conn.execute(&format!("WITH intervals AS (
            SELECT Contig_id, LEAST(Position1,Position2) AS s, GREATEST(Position1,Position2) AS e FROM Contig_directRepeats
            UNION ALL SELECT Contig_id, LEAST(Position1prime,Position2prime),GREATEST(Position1prime,Position2prime) FROM Contig_directRepeats
            UNION ALL SELECT Contig_id, LEAST(Position1,Position2),GREATEST(Position1,Position2) FROM Contig_invertedRepeats
            UNION ALL SELECT Contig_id, LEAST(Position1prime,Position2prime),GREATEST(Position1prime,Position2prime) FROM Contig_invertedRepeats
        ), previous AS (
            SELECT *, MAX(e) OVER(PARTITION BY Contig_id ORDER BY s,e ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING) AS prior_end FROM intervals
        ), islands AS (
            SELECT *, SUM(CASE WHEN prior_end IS NULL OR s>prior_end+1 THEN 1 ELSE 0 END) OVER(PARTITION BY Contig_id ORDER BY s,e) AS island FROM previous
        ), merged AS (SELECT Contig_id,island,MIN(s) AS s,MAX(e) AS e FROM islands GROUP BY Contig_id,island),
        totals AS (SELECT Contig_id,SUM(e-s+1) AS bases FROM merged GROUP BY Contig_id)
        UPDATE Contig SET Duplication_percentage=CAST(ROUND(CAST(t.bases AS DOUBLE)*100.0*{scale}/Contig.Contig_length) AS INTEGER)
        FROM totals t WHERE Contig.Contig_id=t.Contig_id AND Contig.Contig_length>0"),[])?;
        if self.is_mag_mode {
            conn.execute("WITH summary AS (
                SELECT a.MAG_id,CAST(ROUND(SUM(CAST(c.Duplication_percentage AS DOUBLE)*c.Contig_length)/NULLIF(SUM(c.Contig_length),0)) AS INTEGER) AS duplication
                FROM MAG_contigs_association a JOIN Contig c USING(Contig_id)
                WHERE c.Duplication_percentage IS NOT NULL GROUP BY a.MAG_id)
                UPDATE MAG SET Duplication_percentage=s.duplication FROM summary s WHERE MAG.MAG_id=s.MAG_id",[])?;
        }
        Ok(())
    }

    pub(crate) fn write_blast_mode(&self, mode: &str) -> Result<()> {
        let conn = self.lock_conn()?;
        // Legacy booleans describe prior scope; they never authorize a new search.
        conn.execute_batch("INSERT INTO Database_metadata SELECT 'Blast_mode', CASE WHEN Value='true' THEN 'all' ELSE 'none' END FROM Database_metadata WHERE Key='Blast_enabled' ON CONFLICT DO NOTHING")?;
        drop(conn);
        self.lock_conn()?.execute("INSERT OR REPLACE INTO Database_metadata VALUES ('Blast_mode', ?)", params![mode])?;
        Ok(())
    }
    pub(crate) fn write_blast_parameters(&self) -> Result<()> {
        self.lock_conn()?.execute("INSERT OR REPLACE INTO Database_metadata VALUES ('Blast_parameters', ?)", params![crate::processing::BLAST_PARAMETERS])?;
        Ok(())
    }

    pub(crate) fn prepare_terminase_cache(&mut self, enabled: bool) -> Result<()> {
        if enabled {
            let conn = self.conn.get_mut().map_err(|e| anyhow::anyhow!("{e}"))?;
            self.terminase_cache = build_terminase_cache(conn);
        } else { self.terminase_cache.clear(); }
        Ok(())
    }

    /// Expose the underlying connection to sibling modules (e.g. `mag_blob`)
    /// that need to both read existing blob data and append MAG-scale blobs
    /// under a single lock.
    pub(crate) fn lock_conn(&self) -> Result<std::sync::MutexGuard<'_, Connection>> {
        self.conn.lock().map_err(|e| anyhow::anyhow!("Lock poisoned: {}", e))
    }

    pub fn checkpoint(&self) -> Result<()> {
        let conn = self.conn.lock().map_err(|e| anyhow::anyhow!("Lock poisoned: {}", e))?;
        conn.execute("FORCE CHECKPOINT", [])
            .context("Failed to checkpoint database")?;
        self.flush_size_report(false)?;
        Ok(())
    }

    /// Create a new database and return a writer for sequential sample insertion.
    pub fn create(
        db_path: &Path,
        contigs: &[ContigInfo],
        annotations: &[FeatureAnnotation],
        contig_qualifiers: &[(i64, HashMap<String, String>)],
        has_bam: bool,
        is_mag_mode: bool,
    ) -> Result<Self> {
        Self::create_empty_or_populated(db_path, contigs, annotations, contig_qualifiers,
            has_bam, is_mag_mode, !annotations.is_empty())
    }

    /// Create the schema before reading annotation files. Heavy inputs are appended
    /// one file at a time; only the lightweight lookup caches survive each batch.
    pub(crate) fn create_streaming(db_path: &Path, has_bam: bool, is_mag_mode: bool) -> Result<Self> {
        let writer = Self::create_empty_or_populated(db_path, &[], &[], &[], has_bam, is_mag_mode, true)?;
        writer.lock_conn()?.execute_batch(
            "CREATE TABLE Annotation_import_keys (Annotation_id BIGINT, Self_key VARCHAR, Parent_key VARCHAR, Locus_tag VARCHAR)"
        )?;
        Ok(writer)
    }



    pub(crate) fn append_annotation_batch(
        &mut self, contigs: &[ContigInfo], annotations: &[FeatureAnnotation],
        qualifiers: &[(i64, HashMap<String, String>)], contig_offset: i64, annotation_offset: i64,
    ) -> Result<()> {
        let conn = self.conn.get_mut().map_err(|e| anyhow::anyhow!("Lock poisoned: {e}"))?;
        insert_contigs_with_offset(conn, contigs, self.is_mag_mode, contig_offset)?;
        insert_contig_sequences_with_offset(conn, contigs, contig_offset)?;
        insert_annotation_batch(conn, annotations, annotation_offset)?;
        insert_contig_qualifiers(conn, qualifiers)?;
        {
            let mut keys = conn.appender("Annotation_import_keys")?;
            for (i, ann) in annotations.iter().enumerate() {
                keys.append_row(params![annotation_offset + i as i64 + 1,
                    &ann.self_key, &ann.parent_key, ann.qualifiers.get("locus_tag")])?;
            }
            keys.flush()?;
        }
        for (i, contig) in contigs.iter().enumerate() {
            let id = contig_offset + i as i64 + 1;
            self.contig_name_to_id.insert(contig.name.clone(), id);
            self.contig_id_to_length.insert(id, contig.length as i32);
        }
        self.record_import_sizes(contigs, annotations, qualifiers)?;
        self.flush_size_report(false)?;
        Ok(())
    }

    /// Resolve across all input files using spillable SQL, preserving the original
    /// first-occurrence semantics even when a parent or locus occurs in another batch.
    pub(crate) fn finish_annotation_import(&mut self) -> Result<()> {
        let conn = self.conn.get_mut().map_err(|e| anyhow::anyhow!("Lock poisoned: {e}"))?;
        eprintln!("Resolving annotation parents and isoforms across input files...");
        conn.execute_batch(r#"
            CREATE TEMP TABLE Import_parents AS
                SELECT Self_key, min(Annotation_id) AS Parent_id
                FROM Annotation_import_keys WHERE Self_key IS NOT NULL GROUP BY Self_key;
            UPDATE Contig_annotation_core AS a SET Parent_annotation_id = p.Parent_id
                FROM Annotation_import_keys k LEFT JOIN Import_parents p ON k.Parent_key = p.Self_key
                WHERE a.Annotation_id = k.Annotation_id
                  AND a.Parent_annotation_id IS DISTINCT FROM p.Parent_id;
            CREATE TEMP TABLE Import_main_mrna AS
                SELECT k.Locus_tag, min(a.Annotation_id) AS Main_id
                FROM Contig_annotation_core a JOIN Annotation_import_keys k USING (Annotation_id)
                WHERE a.Type = 'mRNA' AND k.Locus_tag IS NOT NULL GROUP BY k.Locus_tag;
            CREATE TEMP TABLE Import_main_flat AS
                SELECT k.Locus_tag, a.Type, min(a.Annotation_id) AS Main_id
                FROM Contig_annotation_core a JOIN Annotation_import_keys k USING (Annotation_id)
                WHERE a.Parent_annotation_id IS NULL AND a.Type <> 'mRNA' AND k.Locus_tag IS NOT NULL
                GROUP BY k.Locus_tag, a.Type;
            UPDATE Contig_annotation_core AS a SET Main_isoform =
                CASE WHEN k.Locus_tag IS NULL THEN NULL
                     WHEN a.Type = 'mRNA' THEN a.Annotation_id = m.Main_id
                     WHEN a.Parent_annotation_id IS NOT NULL THEN pm.Main_id IS NOT NULL
                     ELSE a.Annotation_id = f.Main_id END
                FROM Annotation_import_keys k
                LEFT JOIN Import_main_mrna m ON k.Locus_tag = m.Locus_tag
                LEFT JOIN Contig_annotation_core ac ON ac.Annotation_id = k.Annotation_id
                LEFT JOIN Import_main_mrna pm ON ac.Parent_annotation_id = pm.Main_id
                LEFT JOIN Import_main_flat f ON k.Locus_tag = f.Locus_tag AND ac.Type = f.Type
                WHERE a.Annotation_id = k.Annotation_id;
            INSERT INTO Constants_for_plotting VALUES ('isoforms',
                EXISTS (SELECT 1 FROM Annotation_import_keys WHERE Locus_tag IS NOT NULL
                        GROUP BY Locus_tag HAVING count(*) > 1))
                ON CONFLICT (Constant) DO UPDATE SET Status = excluded.Status;
            DROP TABLE Import_main_flat;
            DROP TABLE Import_main_mrna;
            DROP TABLE Import_parents;
            DROP TABLE Annotation_import_keys;
        "#)?;
        populate_annotated_types(conn)?;
        self.terminase_cache.clear();
        conn.execute_batch("CHECKPOINT")?;
        Ok(())
    }



    /// Returns whether this database is in MAG view mode (derived from the
    /// `View_mode` metadata row on open, or from the create-time flag).
    pub fn is_mag_mode(&self) -> bool {
        self.is_mag_mode
    }

    /// Insert a sample and return its ID.
    pub fn insert_sample(&self, sample_name: &str, sequencing_type: &str, total_reads: u64, mapped_reads: u64, circular_mapping: bool) -> Result<i64> {
        let conn=self.lock_conn()?;
        let stats = self.fastq_stats.get(sample_name);
        let reads = stats.map_or(total_reads as i64, |s| s.reads);
        let bases = stats.map(|s| s.bases);
        let pairs = stats.map(|s| s.pairs);
        let existing:Option<(i64,String)>= {
            let mut stmt=conn.prepare("SELECT s.Sample_id, COALESCE(p.State,'complete') FROM Sample s LEFT JOIN Sample_processing p USING(Sample_id) WHERE Sample_name=?")?;
            let mut rows=stmt.query(params![sample_name])?;
            match rows.next()? { Some(row)=>Some((row.get(0)?,row.get(1)?)),None=>None }
        };
        let sample_id=if let Some((id,state))=existing {
            anyhow::ensure!(state!="complete","Sample '{}' is already complete",sample_name);
            conn.execute("UPDATE Sample_processing SET State='processing',Error=NULL WHERE Sample_id=?",params![id])?;
            Self::clear_sample_payload(&conn,id)?;
            conn.execute("UPDATE Sample SET Sequencing_type=?,Number_of_reads=?,Number_of_mapped_reads=?,Circular_mapping=?,Number_of_bases=?,Number_of_pairs=? WHERE Sample_id=?",
                params![sequencing_type,reads,mapped_reads as i64,circular_mapping,bases,pairs,id])?;
            id
        } else {
            let mut next=self.next_sample_id.lock().map_err(|e|anyhow::anyhow!("{e}"))?;
            let id=*next; *next+=1;
            // State is inserted first: a kill between these statements cannot
            // cause a subsequently inserted Sample row to be mistaken for complete.
            conn.execute("INSERT INTO Sample_processing VALUES (?,'processing',NULL)",params![id])?;
            conn.execute("INSERT INTO Sample (Sample_id,Sample_name,Sequencing_type,Number_of_reads,Number_of_mapped_reads,Circular_mapping,Number_of_bases,Number_of_pairs) VALUES (?,?,?,?,?,?,?,?)",
                params![id,sample_name,sequencing_type,reads,mapped_reads as i64,circular_mapping,bases,pairs])?;
            id
        };
        drop(conn);

        let mut sample_map = self.sample_name_to_id.lock().map_err(|e| anyhow::anyhow!("Lock poisoned: {}", e))?;
        sample_map.insert(sample_name.to_string(), sample_id);

        Ok(sample_id)
    }

    pub(crate) fn update_sample_read_counts(&self, sample_id: i64, total_reads: u64, mapped_reads: u64) -> Result<()> {
        let conn = self.lock_conn()?;
        // MAG streaming finishes after insertion. Preserve any original FASTQ total.
        conn.execute("UPDATE Sample SET Number_of_reads = CASE WHEN Number_of_bases IS NULL THEN ? ELSE Number_of_reads END, Number_of_mapped_reads = ? WHERE Sample_id = ?",
            params![total_reads as i64, mapped_reads as i64, sample_id])?;
        Ok(())
    }

    /// Write all data for a sample (coverage, packaging, misassembly/microdiversity/side_misassembly/topology, feature blobs).
    pub fn write_sample_data(
        &self, sample_name: &str, presences: &[PresenceData], packaging: &[PackagingData],
        misassembly: &[MisassemblyData], microdiversity: &[MicrodiversityData],
        side_misassembly: &[SideMisassemblyData], topology: &[TopologyData],
        feature_blobs: &[(String, i64, crate::blob::EncodedBlob)], circular: bool,
    ) -> Result<()> {
        self.write_sample_data_timed(sample_name, presences, packaging, misassembly,
            microdiversity, side_misassembly, topology, feature_blobs, circular, false).map(|_| ())
    }

    pub fn write_sample_data_timed(
        &self,
        sample_name: &str,
        presences: &[PresenceData],
        packaging: &[PackagingData],
        misassembly: &[MisassemblyData],
        microdiversity: &[MicrodiversityData],
        side_misassembly: &[SideMisassemblyData],
        topology: &[TopologyData],
        feature_blobs: &[(String, i64, crate::blob::EncodedBlob)],
        circular: bool,
        enable_timing: bool,
    ) -> Result<SampleWriteTimings> {
        self.write_sample_batch_timed(sample_name, presences, packaging, misassembly,
            microdiversity, side_misassembly, topology, feature_blobs, circular, enable_timing, true)
    }

    pub(crate) fn write_sample_batch_timed(
        &self,
        sample_name: &str,
        presences: &[PresenceData],
        packaging: &[PackagingData],
        misassembly: &[MisassemblyData],
        microdiversity: &[MicrodiversityData],
        side_misassembly: &[SideMisassemblyData],
        topology: &[TopologyData],
        feature_blobs: &[(String, i64, crate::blob::EncodedBlob)],
        circular: bool,
        enable_timing: bool,
        checkpoint_before_blobs: bool,
    ) -> Result<SampleWriteTimings> {
        let mut timings = SampleWriteTimings::default();
        let sample_id = {
            let sample_map = self.sample_name_to_id.lock().map_err(|e| anyhow::anyhow!("Lock poisoned: {}", e))?;
            *sample_map.get(sample_name).context("Sample not found")?
        };

        let conn = self.conn.lock().map_err(|e| anyhow::anyhow!("Lock poisoned: {}", e))?;

        // Appenders handle their own transactions - no explicit BEGIN/COMMIT needed
        // Insert coverage data
        let start = timed_start(enable_timing);
        write_presences(&conn, sample_id, presences).context("Writing Coverage")?;
        timings.coverage_ns = elapsed_ns(start);
        let start = timed_start(enable_timing);

        // Insert packaging mechanisms
        self.write_packaging(&conn, sample_id, packaging, circular).context("Writing packaging data")?;

        // Insert misassembly data
        write_misassembly(&conn, sample_id, misassembly).context("Writing Misassembly")?;

        // Insert microdiversity data
        write_microdiversity(&conn, sample_id, microdiversity).context("Writing Microdiversity")?;

        // Insert side misassembly data
        write_side_misassembly(&conn, sample_id, side_misassembly).context("Writing Side_misassembly")?;

        // Insert topology data
        write_topology(&conn, sample_id, topology).context("Writing Topology")?;
        timings.metrics_ns = elapsed_ns(start);

        // Flush non-blob WAL data before the heavy blob writes
        let start = timed_start(enable_timing && checkpoint_before_blobs);
        if checkpoint_before_blobs {
            conn.execute("FORCE CHECKPOINT", []).context("Checkpoint before feature BLOBs")?;
        }
        timings.checkpoint_ns = elapsed_ns(start);

        // Insert feature BLOBs (compressed format)
        self.write_feature_blobs_timed(&conn, sample_id, feature_blobs, enable_timing, &mut timings).context("Writing feature BLOBs")?;

        Ok(timings)
    }

    fn write_packaging(
        &self, conn: &Connection, sample_id: i64,
        packaging: &[PackagingData], circular: bool,
    ) -> Result<()> {
        PackagingWriter::new(
            &self.contig_id_to_length, &self.terminase_cache,
            &self.next_packaging_id, &self.next_terminus_id,
        ).write(conn, sample_id, packaging, circular)
    }

    /// Write one MAG-level coverage summary row, computed from raw
    /// per-position data (see `mag_blob::compute_mag_coverage_stats_from_raw`).
    pub fn write_mag_coverage(
        &self, conn: &Connection, mag_id: i64, sample_id: i64,
        s: &crate::types::MagCoverageStats,
    ) -> Result<()> {
        metrics::write_mag_coverage(conn, mag_id, sample_id, s)
    }

    pub(crate) fn write_mag_coverages(
        &self, conn: &Connection, sample_id: i64,
        results: &[(String, i64, crate::types::MagCoverageStats)],
    ) -> Result<()> {
        metrics::write_mag_coverages(conn, sample_id, results)
    }



    /// Get the contig ID for a contig name.
    pub fn get_contig_id(&self, name: &str) -> Option<i64> {
        self.contig_name_to_id.get(name).copied()
    }

    pub fn contig_name_to_id_map(&self) -> &HashMap<String, i64> {
        &self.contig_name_to_id
    }

    /// Get all contig names currently in the database.
    pub fn contig_names(&self) -> Vec<String> {
        self.contig_name_to_id.keys().cloned().collect()
    }

    pub fn create_serve_indexes(&self) -> Result<f64> {
        const SERVE_INDEXES: &[(&str, &str, &str)] = &[
            ("idx_annot_core",           "Contig_annotation_core",  "(Contig_id, \"Type\")"),
            ("idx_mag_contigs_contig",   "MAG_contigs_association", "(Contig_id)"),
            ("idx_annot_qualifier_aid",  "Annotation_qualifier",    "(Annotation_id)"),
            ("idx_annot_qualifier_key",  "Annotation_qualifier",    "(\"Key\")"),
            ("idx_contig_qualifier_key", "Contig_qualifier",        "(\"Key\")"),
            ("idx_phage_termini_pkg",    "Phage_termini",           "(Packaging_id)"),
        ];

        eprintln!();
        eprintln!("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━");
        eprintln!("### Building query indexes...");
        eprintln!();

        let conn = self.conn.lock().map_err(|e| anyhow::anyhow!("Lock poisoned: {}", e))?;
        let total_start = std::time::Instant::now();

        for &(idx_name, table_name, columns) in SERVE_INDEXES {
            let exists: bool = conn.query_row(
                "SELECT COUNT(*) > 0 FROM information_schema.tables WHERE table_name = ?",
                params![table_name],
                |row| row.get(0),
            ).with_context(|| format!("Checking table {table_name} before building {idx_name}"))?;
            if !exists {
                eprintln!("[index] {} on {} (skipped, table absent)", idx_name, table_name);
                continue;
            }

            let t = std::time::Instant::now();
            conn.execute(
                &format!("CREATE INDEX IF NOT EXISTS {} ON {} {}", idx_name, table_name, columns),
                [],
            ).with_context(|| format!("Failed to create index {} on {}", idx_name, table_name))?;

            eprintln!("[index] {} on {}: {:.1}s", idx_name, table_name, t.elapsed().as_secs_f64());
        }

        eprintln!();
        let total_secs = total_start.elapsed().as_secs_f64();
        Ok(total_secs)
    }
}



