//! Existing database integration regressions, grouped by behavior.

use super::*;
use crate::types::GCContentData;
use crate::database::views::drop_empty_tables;
use crate::gc_content::{GCStats, GCSkewStats};

#[cfg(test)]
mod annotation_import_tests {
    use super::*;

    fn annotation(contig: i64, kind: &str, locus: Option<&str>, own: Option<&str>, parent: Option<&str>) -> FeatureAnnotation {
        FeatureAnnotation {
            contig_id: contig, start: 1, end: 9, strand: -1, feature_type: kind.into(),
            qualifiers: locus.map(|s| HashMap::from([("locus_tag".into(), s.into())])).unwrap_or_default(),
            nucleotide_sequence: (kind == "CDS").then(|| "ATGAAATAA".into()),
            protein_sequence: (kind == "CDS").then(|| "MK*".into()),
            segments: vec![(1, 3), (7, 9)],
            self_key: own.map(str::to_owned), parent_key: parent.map(str::to_owned),
        }
    }

    #[test]
    fn mag_blast_batches_preserve_query_direction_and_repeat_orientation() {
        let directory = tempfile::tempdir().unwrap();
        let contigs: Vec<_> = ["a", "b"].into_iter().map(|name| ContigInfo {
            name: name.into(), aliases: vec![], length: 100, sequence: None,
        }).collect();
        let writer = DbWriter::create(&directory.path().join("blast.db"), &contigs, &[], &[], false, true).unwrap();
        let hits = vec![
            ("a".into(), "b".into(), 1, 20, 80, 61, 99.0),
            ("b".into(), "a".into(), 80, 61, 1, 20, 88.0),
        ];
        let repeats = vec![
            RepeatsData { contig_name: "a".into(), position1: 1, position2: 20,
                position1prime: 50, position2prime: 69, pident: 97.0, is_direct: true },
            RepeatsData { contig_name: "b".into(), position1: 1, position2: 20,
                position1prime: 80, position2prime: 61, pident: 98.0, is_direct: false },
        ];
        writer.write_mag_blast_batch(&repeats, &hits).unwrap();
        // An exact repeat of the directed row is ignored; reciprocal rows are independent.
        writer.write_mag_blast_batch(&[], &hits[1..]).unwrap();
        writer.write_mag_blast_batch(&[], &[("b".into(), "a".into(), 30, 40, 10, 20, 96.0)]).unwrap();
        let conn = writer.lock_conn().unwrap();
        let mut stmt = conn.prepare("SELECT Contig_id_1, Contig_id_2, Position1, Position2, Position1prime, Position2prime, Pident FROM Contig_blast_hits ORDER BY Position1").unwrap();
        let stored = stmt.query_map([], |r| Ok((r.get::<_, i64>(0)?, r.get::<_, i64>(1)?, r.get::<_, i32>(2)?, r.get::<_, i32>(3)?, r.get::<_, i32>(4)?, r.get::<_, i32>(5)?, r.get::<_, i32>(6)?)))
            .unwrap().collect::<duckdb::Result<Vec<_>>>().unwrap();
        let scale = crate::types::get_column_scale("Contig_directRepeats", "Pident");
        assert_eq!(stored, vec![(1, 2, 1, 20, 80, 61, (99.0 * scale).round() as i32),
                              (2, 1, 30, 40, 10, 20, (96.0 * scale).round() as i32),
                              (2, 1, 80, 61, 1, 20, (88.0 * scale).round() as i32)]);
        for table in ["Contig_directRepeats", "Contig_invertedRepeats"] {
            assert_eq!(conn.query_row(&format!("SELECT count(*) FROM {table}"), [], |r| r.get::<_, i64>(0)).unwrap(), 1);
        }
        assert_eq!(conn.query_row("SELECT count(*) FROM Mag_blast_batch", [], |r| r.get::<_, i64>(0)).unwrap(), 0);
        drop(stmt);
        drop(conn);
        writer.write_intercontig_hit_features().unwrap();
        let conn = writer.lock_conn().unwrap();
        for id in [1,2] {
            let mut stmt = conn.prepare("SELECT CAST(Chunk_idx AS INTEGER),Data FROM Contig_blob_chunk WHERE Contig_id=? AND Feature_id=? ORDER BY Chunk_idx").unwrap();
            let chunks = stmt.query_map(params![id,feature_name_to_id("hit_count").unwrap()], |r| Ok((r.get::<_,i32>(0)?,r.get::<_,Vec<u8>>(1)?))).unwrap().collect::<duckdb::Result<Vec<_>>>().unwrap();
            let (_, values, _, _) = crate::blob::decode_sparse_from_chunks(&chunks).unwrap();
            assert!(!values.is_empty());
            assert!(values.iter().all(|&count| count==1), "Reciprocal row was counted twice for query {id}");
        }

    }

    #[test]
    fn batched_annotations_match_monolithic_including_cross_batch_relationships() {
        use crate::db::table_rows;
        let directory = tempfile::tempdir().unwrap();
        let contigs = vec![
            ContigInfo { name: "a".into(), aliases: vec![], length: 9, sequence: Some(b"ATGAAATAA".to_vec()) },
            ContigInfo { name: "b".into(), aliases: vec![], length: 9, sequence: Some(b"TTATTTCAT".to_vec()) },
        ];
        let mut annotations = vec![
            annotation(1, "CDS", Some("late-parent"), None, Some("later")),
            annotation(1, "mRNA", Some("shared"), Some("first"), None),
            annotation(1, "CDS", Some("flat"), None, None),
            annotation(2, "mRNA", Some("late-parent"), Some("later"), None),
            annotation(2, "mRNA", Some("shared"), Some("second"), None),
            annotation(2, "CDS", Some("shared"), None, Some("first")),
            annotation(2, "CDS", Some("shared"), None, Some("second")),
            annotation(2, "CDS", Some("flat"), None, Some("missing")),
            annotation(2, "CDS", None, None, None),
        ];
        annotations[8].qualifiers.insert("function".into(), "tail".into());
        annotations[0].qualifiers.insert("translation".into(), "MK*".into());
        let quals = vec![(1, HashMap::from([("organism".into(), "first organism".into())])),
                         (2, HashMap::from([("organism".into(), "second organism".into())]))];
        let reference = DbWriter::create(&directory.path().join("reference.db"), &contigs, &annotations, &quals, false, true).unwrap();
        let mut streamed = DbWriter::create_streaming(&directory.path().join("streamed.db"), false, true).unwrap();
        streamed.append_annotation_batch(&contigs[..1], &annotations[..3], &quals[..1], 0, 0).unwrap();
        streamed.append_annotation_batch(&contigs[1..], &annotations[3..], &quals[1..], 1, 3).unwrap();
        streamed.finish_annotation_import().unwrap();
        for table in ["Contig", "Contig_sequence", "Contig_annotation_core", "Annotation_sequence", "Annotation_qualifier", "Annotation_segments", "Contig_qualifier", "Annotated_types", "Constants_for_plotting", "Color_templates", "Color_rules"] {
            assert_eq!(table_rows(&reference, table), table_rows(&streamed, table), "table {table}");
        }
        assert_eq!(streamed.get_contig_id("b"), Some(2));
    }
}

#[cfg(test)]
mod sample_write_timing_tests {
    use super::*;

    #[test]
    fn timed_blob_write_counts_only_stored_rows_and_payload() {
        let directory = tempfile::tempdir().unwrap();
        let writer = DbWriter::create(&directory.path().join("timed.db"),
            &[ContigInfo { name: "a".into(), aliases: vec![], length: 100, sequence: None }],
            &[], &[], true, false).unwrap();
        let sample = writer.insert_sample("sample", "single-short", 1, 1, false).unwrap();
        let encoded = crate::blob::encode_dense_blob(&vec![1; 100], crate::types::get_value_scale("primary_reads"), 100);
        let expected_zoom = encoded.zoom.len() as u64;
        let expected_chunks = encoded.chunks.len() as u64;
        let expected_bytes = encoded.chunks.iter().filter(|c| encoded.should_store_chunk(c)).map(|c| c.len() as u64).sum::<u64>();
        let empty = crate::blob::encode_dense_blob(&vec![0; 100], crate::types::get_value_scale("primary_reads"), 100);
        let blobs = vec![("primary_reads".into(), 1, encoded), ("primary_reads".into(), 1, empty)];
        let timings = writer.write_sample_data_timed("sample", &[], &[], &[], &[], &[], &[], &blobs, false, true).unwrap();
        assert_eq!((timings.zoom_rows, timings.chunk_rows, timings.zoom_bytes, timings.chunk_bytes),
            (1, expected_chunks, expected_zoom, expected_bytes));
        assert!(timings.blob_append_ns > 0);
        assert!(timings.checkpoint_ns > 0);
        let conn = writer.lock_conn().unwrap();
        let zoom: (u64, u64) = conn.query_row("SELECT count(*), sum(octet_length(Zoom_data)) FROM Feature_blob WHERE Sample_id = ?",
            params![sample], |row| Ok((row.get(0)?, row.get(1)?))).unwrap();
        let chunks: (u64, u64) = conn.query_row("SELECT count(*), sum(octet_length(Data)) FROM Feature_blob_chunk WHERE Sample_id = ?",
            params![sample], |row| Ok((row.get(0)?, row.get(1)?))).unwrap();
        assert_eq!(zoom, (timings.zoom_rows, timings.zoom_bytes));
        assert_eq!(chunks, (timings.chunk_rows, timings.chunk_bytes));
        drop(conn);
        writer.insert_sample("untimed", "single-short", 1, 1, false).unwrap();
        let untimed = writer.write_sample_data_timed("untimed", &[], &[], &[], &[], &[], &[], &blobs, false, false).unwrap();
        assert_eq!((untimed.blob_append_ns, untimed.zoom_rows, untimed.chunk_bytes), (0, 0, 0));
    }
}

#[cfg(test)]
mod size_report_tests {
    use super::*;
    #[test]
    fn sparse_write_preserves_indices_and_reports_only_stored_payload() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("sizes.db");
        let length = 3 * crate::blob::CHUNK_SIZE;
        let writer = DbWriter::create(&path, &[ContigInfo { name: "a".into(), aliases: vec![], length: length as usize, sequence: None }], &[], &[], true, false).unwrap();
        assert!(!directory.path().join("sizes.db.size.tsv").exists());
        assert!(writer.enable_size_report(&path).unwrap());
        assert!(!writer.enable_size_report(&path).unwrap());
        let sample = writer.insert_sample("a", "single-short", 1, 1, false).unwrap();
        let positions = vec![crate::blob::CHUNK_SIZE + 7];
        let values = vec![3];
        let encoded = crate::blob::encode_sparse_blob(&positions, &values, None, crate::blob::MetadataFlags::default(), crate::types::get_value_scale("mismatches"), length);
        let expected_zoom = encoded.zoom.len();
        let expected_chunk = encoded.chunks[1].len();
        let conn = writer.lock_conn().unwrap();
        let mut timing = SampleWriteTimings::default();
        writer.write_feature_blobs_timed(&conn, sample, &[("mismatches".into(), 1, encoded)], true, &mut timing).unwrap();
        let mut stmt = conn.prepare("SELECT Chunk_idx, Data FROM Feature_blob_chunk ORDER BY Chunk_idx").unwrap();
        let chunks = stmt.query_map([], |r| Ok((r.get::<_, i32>(0)?, r.get::<_, Vec<u8>>(1)?))).unwrap().collect::<duckdb::Result<Vec<_>>>().unwrap();
        assert_eq!(chunks.len(), 1);
        assert_eq!(chunks[0].0, 1);
        let (decoded_pos, decoded_values, _, _) = crate::blob::decode_sparse_from_chunks(&chunks).unwrap();
        assert_eq!(decoded_pos, positions); assert_eq!(decoded_values, values);
        assert_eq!(timing.chunk_rows, 1);
        let report = std::fs::read_to_string(directory.path().join("sizes.db.size.tsv")).unwrap();
        assert!(report.contains(&format!("Feature_blob\tmismatches\t1\t1\t{}\t{}\t", expected_zoom, expected_chunk)));
        assert!(report.lines().any(|l| l.starts_with("Feature_blob\tmismatches\t") && l.split('\t').nth(8) == Some("2")));
        drop(stmt); drop(conn);
        writer.finalize().unwrap();
        assert!(std::fs::read_to_string(directory.path().join("sizes.db.size.tsv")).unwrap().contains("# status=complete"));
    }
}

#[cfg(test)]
mod repeat_conversion_memory_tests {
    use super::*;

    fn writer(path: &Path) -> DbWriter {
        let contigs = ["a", "b"].iter().map(|name| ContigInfo {
            name: name.to_string(), aliases: vec![], length: 100, sequence: None,
        }).collect::<Vec<_>>();
        DbWriter::create(path, &contigs, &[], &[], false, false).unwrap()
    }
    fn assert_no_conversion_tables(writer: &DbWriter) {
        let conn = writer.lock_conn().unwrap();
        let count: u64 = conn.query_row(
            "SELECT count(*) FROM information_schema.tables WHERE table_name IN
             ('Repeat_conversion_ids', 'Contig_direct_repeat_count', 'Contig_inverted_repeat_count',
              'Contig_direct_repeat_identity', 'Contig_inverted_repeat_identity')",
            [], |r| r.get(0)).unwrap();
        assert_eq!(count, 0);
    }
    #[test]
    fn empty_repeats_skip_all_conversion_state() {
        let directory = tempfile::tempdir().unwrap();
        let writer = writer(&directory.path().join("empty.db"));
        writer.convert_repeat_blobs(&[]).unwrap();
        writer.convert_repeat_blobs(&[1, 2]).unwrap();
        assert_no_conversion_tables(&writer);
        let conn = writer.lock_conn().unwrap();
        assert_eq!(conn.query_row("SELECT count(*) FROM Contig_blob", [], |r| r.get::<_, u64>(0)).unwrap(), 0);
    }
    #[test]
    fn conversion_selects_only_requested_contigs_without_duplicate_events() {
        let directory = tempfile::tempdir().unwrap();
        // Exercise either repeat table as the only populated source.
        for direct in [true, false] {
            let writer = writer(&directory.path().join(format!("{direct}.db")));
            let repeats = ["a", "b"].iter().map(|name| RepeatsData {
                contig_name: name.to_string(), position1: 1, position2: 20,
                position1prime: 50, position2prime: 69, pident: 97.0, is_direct: direct,
            }).collect::<Vec<_>>();
            writer.write_repeats(&repeats).unwrap();
            writer.convert_repeat_blobs(&[1, 1]).unwrap();
            assert_no_conversion_tables(&writer);
            {
                let conn = writer.lock_conn().unwrap();
                assert_eq!(conn.query_row("SELECT count(*) FROM Contig_blob WHERE Contig_id = 2", [], |r| r.get::<_, u64>(0)).unwrap(), 0);
                let feature = if direct { "direct_repeat_count" } else { "inverted_repeat_count" };
                let fid = feature_name_to_id(feature).unwrap();
                let mut stmt = conn.prepare("SELECT Chunk_idx, Data FROM Contig_blob_chunk WHERE Contig_id = 1 AND Feature_id = ? ORDER BY Chunk_idx").unwrap();
                let chunks = stmt.query_map(params![fid], |r| Ok((r.get::<_, i32>(0)?, r.get::<_, Vec<u8>>(1)?)))
                    .unwrap().collect::<duckdb::Result<Vec<_>>>().unwrap();
                let (positions, values, _, _) = crate::blob::decode_sparse_from_chunks(&chunks).unwrap();
                assert_eq!(positions, vec![0, 19, 20]);
                assert_eq!(values, vec![1, 1, 0]);
                assert_eq!(conn.query_row("SELECT count(*) FROM Contig_blob WHERE Contig_id = 1", [], |r| r.get::<_, u64>(0)).unwrap(), 2);
            }
            // The temporary selection table must be gone so a later conversion can run.
            writer.convert_repeat_blobs(&[2]).unwrap();
            assert_no_conversion_tables(&writer);
            let conn = writer.lock_conn().unwrap();
            assert_eq!(conn.query_row("SELECT count(*) FROM Contig_blob WHERE Contig_id = 2", [], |r| r.get::<_, u64>(0)).unwrap(), 2);
        }
    }
    #[test]
    fn repeat_regeneration_replaces_selected_rows_and_clears_removed_repeats() {
        let directory=tempfile::tempdir().unwrap();
        let writer=writer(&directory.path().join("regenerate.db"));
        writer.write_repeats(&[RepeatsData {contig_name:"a".into(),position1:1,position2:20,position1prime:50,position2prime:69,pident:97.,is_direct:true}]).unwrap();
        writer.convert_repeat_blobs(&[1]).unwrap();
        writer.convert_repeat_blobs(&[1]).unwrap();
        assert_no_conversion_tables(&writer);
        assert_eq!(writer.lock_conn().unwrap().query_row("SELECT count(*) FROM Contig_blob",[],|r|r.get::<_,u64>(0)).unwrap(),2);
        writer.lock_conn().unwrap().execute("DELETE FROM Contig_directRepeats",[]).unwrap();
        writer.convert_repeat_blobs(&[1]).unwrap();
        assert_eq!(writer.lock_conn().unwrap().query_row("SELECT count(*) FROM Contig_blob",[],|r|r.get::<_,u64>(0)).unwrap(),0);
    }

    #[test]
    fn partial_repeat_upgrade_rebuilds_every_existing_blob() {
        let directory=tempfile::tempdir().unwrap();
        let writer=writer(&directory.path().join("upgrade.db"));
        let repeats=["a","b"].iter().map(|name| RepeatsData {contig_name:name.to_string(),position1:1,position2:20,position1prime:50,position2prime:69,pident:97.,is_direct:true}).collect::<Vec<_>>();
        writer.write_repeats(&repeats).unwrap();
        writer.convert_repeat_blobs(&[1,2]).unwrap();
        writer.lock_conn().unwrap().execute_batch("UPDATE Database_metadata SET Value='interval-v1' WHERE Key='Repeat_blob_encoding'; UPDATE Contig_blob SET Zoom_data='old'::BLOB").unwrap();
        writer.convert_repeat_blobs(&[1]).unwrap();
        assert_no_conversion_tables(&writer);
        let conn=writer.lock_conn().unwrap();
        assert_eq!(conn.query_row("SELECT Value FROM Database_metadata WHERE Key='Repeat_blob_encoding'",[],|r|r.get::<_,String>(0)).unwrap(),"interval-v2");
        assert_eq!(conn.query_row("SELECT count(*) FROM Contig_blob WHERE Zoom_data='old'::BLOB",[],|r|r.get::<_,u64>(0)).unwrap(),0);
        assert_eq!(conn.query_row("SELECT count(*) FROM Contig_blob WHERE Contig_id=2",[],|r|r.get::<_,u64>(0)).unwrap(),2);
    }

    #[test]
    fn failed_repeat_regeneration_rolls_back_blob_deletes_and_marker() {
        let directory=tempfile::tempdir().unwrap();
        let writer=writer(&directory.path().join("rollback.db"));
        writer.write_repeats(&[RepeatsData {contig_name:"a".into(),position1:1,position2:20,position1prime:50,position2prime:69,pident:97.,is_direct:true}]).unwrap();
        writer.convert_repeat_blobs(&[1]).unwrap();
        {
            let conn=writer.lock_conn().unwrap();
            conn.execute_batch("UPDATE Contig_blob SET Zoom_data='old'::BLOB; UPDATE Database_metadata SET Value='interval-v1' WHERE Key='Repeat_blob_encoding'; DROP TABLE Contig_blob_chunk; CREATE TABLE Contig_blob_chunk (Contig_id BIGINT,Feature_id SMALLINT,Chunk_idx SMALLINT,Data INTEGER)").unwrap();
        }
        assert!(writer.convert_repeat_blobs(&[1]).is_err());
        assert_no_conversion_tables(&writer);
        let conn=writer.lock_conn().unwrap();
        assert_eq!(conn.query_row("SELECT count(*) FROM Contig_blob WHERE Zoom_data='old'::BLOB",[],|r|r.get::<_,u64>(0)).unwrap(),2);
        assert_eq!(conn.query_row("SELECT Value FROM Database_metadata WHERE Key='Repeat_blob_encoding'",[],|r|r.get::<_,String>(0)).unwrap(),"interval-v1");
    }

    #[test]
    fn out_of_bounds_repeats_do_not_create_a_last_base_peak() {
        let directory=tempfile::tempdir().unwrap();
        let writer=writer(&directory.path().join("bounds.db"));
        writer.write_repeats(&[RepeatsData {contig_name:"a".into(),position1:200,position2:220,position1prime:300,position2prime:320,pident:97.,is_direct:true}]).unwrap();
        writer.convert_repeat_blobs(&[1]).unwrap();
        assert_eq!(writer.lock_conn().unwrap().query_row("SELECT count(*) FROM Contig_blob",[],|r|r.get::<_,u64>(0)).unwrap(),0);
    }

}

#[cfg(test)]
mod extend_mapping_table_tests {
    use super::*;

    #[test]
    fn extend_restores_mapping_tables_and_preserves_existing_samples() {
        for is_mag_mode in [false, true] {
            for has_existing_mapping in [false, true] {
                let directory = tempfile::tempdir().unwrap();
                let path = directory.path().join("extend.db");
                let contigs = [ContigInfo {
                    name: "a".into(), aliases: vec![], length: 100, sequence: None,
                }];
                let writer = DbWriter::create(&path, &contigs, &[], &[], has_existing_mapping, is_mag_mode).unwrap();
                writer.lock_conn().unwrap().execute(
                    "INSERT INTO Database_metadata (Key, Value) VALUES ('View_mode', ?)",
                    params![if is_mag_mode { "mag" } else { "contig" }],
                ).unwrap();
                if has_existing_mapping {
                    writer.insert_sample("existing", "single-short", 1, 1, false).unwrap();
                    // Finalization removes unused module tables; purge preserves their absence.
                    drop_empty_tables(&writer.lock_conn().unwrap()).unwrap();
                }
                drop(writer);

                let writer = DbWriter::open(&path, &[], &[], &[], true).unwrap();
                let sample_id = writer.insert_sample("new", "single-short", 1, 1, false).unwrap();
                assert_eq!(sample_id, if has_existing_mapping { 2 } else { 1 });
                // Exercise all appenders, including modules without results.
                writer.write_sample_data("new", &[], &[], &[], &[], &[], &[], &[], false).unwrap();
                let conn = writer.lock_conn().unwrap();
                for table in ["Phage_mechanisms", "Phage_termini", "Misassembly", "Microdiversity", "Side_misassembly", "Topology"] {
                    assert_eq!(conn.query_row(&format!("SELECT COUNT(*) FROM {table}"), [],
                        |r| r.get::<_, i64>(0)).unwrap(), 0);
                }
                if is_mag_mode {
                    assert_eq!(conn.query_row("SELECT COUNT(*) FROM MAG_coverage", [],
                        |r| r.get::<_, i64>(0)).unwrap(), 0);
                }
                assert_eq!(conn.query_row("SELECT COUNT(*) FROM Contig", [],
                    |r| r.get::<_, i64>(0)).unwrap(), 1);
            }
        }
    }
}

#[cfg(test)]
mod bulk_mag_tests {
    use super::*;
    #[test]
    fn bulk_mag_members_preserve_ties_offsets_weighted_stats_and_extension() {
        let directory = tempfile::tempdir().unwrap();
        let contigs = [("a",100), ("b",100), ("c",50)].iter().map(|(name,length)| ContigInfo {
            name: name.to_string(), aliases: vec![], length: *length, sequence: None }).collect::<Vec<_>>();
        let writer = DbWriter::create(&directory.path().join("mags.db"), &contigs, &[], &[], false, true).unwrap();
        writer.lock_conn().unwrap().execute_batch("UPDATE Contig SET GC_mean = CASE Contig_id WHEN 1 THEN 20 WHEN 2 THEN 40 ELSE NULL END").unwrap();
        let mag = ("first".to_owned(), vec!["b".into(), "c".into(), "a".into()]);
        writer.write_mags(&[mag.clone()]).unwrap();
        writer.write_mags(&[mag, ("second".into(), vec!["c".into()])]).unwrap();
        let conn = writer.lock_conn().unwrap();
        let summary = conn.query_row("SELECT MAG_length, Number_of_contigs, N50, GC_mean FROM MAG WHERE MAG_id=1", [],
            |r| Ok((r.get::<_,i64>(0)?, r.get::<_,i64>(1)?, r.get::<_,i64>(2)?, r.get::<_,i32>(3)?))).unwrap();
        assert_eq!(summary, (250,3,100,30));
        let mut stmt = conn.prepare("SELECT Contig_id, Offset_in_MAG FROM MAG_contigs_association WHERE MAG_id=1 ORDER BY Offset_in_MAG").unwrap();
        let rows = stmt.query_map([], |r| Ok((r.get::<_,i64>(0)?,r.get::<_,i64>(1)?)))
            .unwrap().collect::<duckdb::Result<Vec<_>>>().unwrap();
        assert_eq!(rows, vec![(2,0),(1,100),(3,200)]);
        assert_eq!(conn.query_row("SELECT count(*) FROM MAG", [], |r| r.get::<_,u64>(0)).unwrap(), 2);
        assert_eq!(conn.query_row("SELECT count(*) FROM MAG WHERE Number_of_samples IS NULL", [],
            |r| r.get::<_,u64>(0)).unwrap(), 2);
        assert_eq!(conn.query_row("SELECT count(*) FROM information_schema.tables WHERE table_name='Mag_member_input'", [], |r| r.get::<_,u64>(0)).unwrap(), 0);
    }
}

#[cfg(test)]
mod staged_gc_tests {
    use super::*;
    #[test]
    fn staged_batches_match_immediate_updates_and_leave_other_contigs_unchanged() {
        let directory = tempfile::tempdir().unwrap();
        let contigs = ["a", "b", "untouched"].iter().map(|name| ContigInfo {
            name: name.to_string(), aliases: vec![], length: 100, sequence: None }).collect::<Vec<_>>();
        let baseline = DbWriter::create(&directory.path().join("baseline.db"), &contigs, &[], &[], false, false).unwrap();
        let staged = DbWriter::create(&directory.path().join("staged.db"), &contigs, &[], &[], false, false).unwrap();
        for (name, mean) in [("a", 42.25), ("b", 60.5)] {
            let data = GCContentData { contig_name: name.into(), gc_values: vec![], skew_values: vec![],
                stats: GCStats { average: mean, sd: 3.25 },
                skew_stats: GCSkewStats { amplitude: 0.25, percent_positive: 51.5 } };
            baseline.update_contig_gc_stats(&[data.clone()]).unwrap();
            staged.stage_contig_gc_stats(&[data]).unwrap();
        }
        staged.flush_contig_gc_stats().unwrap();
        let rows = |writer: &DbWriter| {
            let conn = writer.lock_conn().unwrap();
            let mut stmt = conn.prepare("SELECT GC_mean, GC_sd, GC_skew_amplitude, Positive_GC_skew_windows_percentage FROM Contig ORDER BY Contig_id").unwrap();
            stmt.query_map([], |r| Ok((r.get::<_,Option<i32>>(0)?, r.get::<_,Option<i32>>(1)?,
                r.get::<_,Option<i32>>(2)?, r.get::<_,Option<i32>>(3)?))).unwrap().collect::<duckdb::Result<Vec<_>>>().unwrap()
        };
        assert_eq!(rows(&staged), rows(&baseline));
        assert_eq!(rows(&staged)[2], (None,None,None,None));
    }
}

#[cfg(test)]
mod sample_recovery_tests {
    use super::*;
    #[test]
    fn partial_samples_reuse_ids_clear_payload_and_reject_completed_retries() {
        let directory=tempfile::tempdir().unwrap();
        let path=directory.path().join("recovery.db");
        let contigs=vec![ContigInfo{name:"a".into(),aliases:vec![],length:100,sequence:None}];
        let writer=DbWriter::create(&path,&contigs,&[],&[],true,false).unwrap();
        let id=writer.insert_sample("sample","single-short",10,10,false).unwrap();
        {
            let conn=writer.lock_conn().unwrap();
            writer.write_feature_blobs(&conn,id,&[("primary_reads".into(),1,
                crate::blob::encode_dense_blob(&vec![1;100],crate::types::ValueScale::Raw,100))]).unwrap();
        }
        writer.sample_failed("sample","injected failure").unwrap();
        drop(writer);
        let writer=DbWriter::open(&path,&[],&[],&[],true).unwrap();
        assert_eq!(writer.insert_sample("sample","single-short",20,20,false).unwrap(),id);
        {
            let conn=writer.lock_conn().unwrap();
            for table in ["Feature_blob","Feature_blob_chunk"] {
                assert_eq!(conn.query_row(&format!("SELECT count(*) FROM {table} WHERE Sample_id=?"),params![id],|r|r.get::<_,u64>(0)).unwrap(),0);
            }
        }
        // Simulate a kill while the retried sample is processing, without a
        // failure callback to clear its newly appended rows.
        {
            let conn=writer.lock_conn().unwrap();
            writer.write_feature_blobs(&conn,id,&[("primary_reads".into(),1,
                crate::blob::encode_dense_blob(&vec![2;100],crate::types::ValueScale::Raw,100))]).unwrap();
        }
        drop(writer);
        let writer=DbWriter::open(&path,&[],&[],&[],true).unwrap();
        assert_eq!(writer.insert_sample("sample","single-short",20,20,false).unwrap(),id);
        assert_eq!(writer.lock_conn().unwrap().query_row("SELECT count(*) FROM Feature_blob",[],|r|r.get::<_,u64>(0)).unwrap(),0);
        writer.sample_complete("sample").unwrap();
        assert!(writer.insert_sample("sample","single-short",30,30,false).is_err());
    }
    #[test]
    fn encoding_failure_is_rejected_before_any_blob_row_is_written() {
        let directory=tempfile::tempdir().unwrap();
        let writer=DbWriter::create(&directory.path().join("bad.db"),&[ContigInfo{name:"a".into(),aliases:vec![],length:1,sequence:None}],&[],&[],true,false).unwrap();
        let id=writer.insert_sample("sample","single-short",1,1,false).unwrap();
        let blob=crate::blob::EncodedBlob{error:Some("injected compressor failure".into()),zoom:vec![],chunks:vec![]};
        let conn=writer.lock_conn().unwrap();
        assert!(writer.write_feature_blobs(&conn,id,&[("primary_reads".into(),1,blob)]).is_err());
        assert_eq!(conn.query_row("SELECT count(*) FROM Feature_blob",[],|r|r.get::<_,u64>(0)).unwrap(),0);
    }
    #[test]
    fn intercontig_curves_split_mag_hits_and_clear_stale_rows() {
        for mag_mode in [false, true] {
            let directory = tempfile::tempdir().unwrap();
            let contigs = ["a", "b", "c"].iter().map(|name| ContigInfo {
                name: name.to_string(), aliases: vec![], length: 20, sequence: None,
            }).collect::<Vec<_>>();
            let writer = DbWriter::create(&directory.path().join("hits.db"), &contigs, &[], &[], false, mag_mode).unwrap();
            if mag_mode {
                writer.write_mags(&[("one".into(), vec!["a".into(), "b".into()]), ("two".into(), vec!["c".into()])]).unwrap();
            }
            writer.lock_conn().unwrap().execute_batch("INSERT INTO Contig_blast_hits VALUES (1,2,1,10,1,10,990000),(1,3,1,10,1,10,980000),(1,1,1,5,6,10,1000000)").unwrap();
            writer.write_intercontig_hit_features().unwrap();
            for (name, expected) in [("hit_count", 1), ("hit_identity", 1), ("hit_count_within_mag", if mag_mode { 1 } else { 0 }), ("hit_identity_within_mag", if mag_mode { 1 } else { 0 })] {
                let count = writer.lock_conn().unwrap().query_row("SELECT count(*) FROM Contig_blob WHERE Feature_id=?", params![feature_name_to_id(name).unwrap()], |r| r.get::<_, i64>(0)).unwrap();
                assert_eq!(count, expected, "{name} in MAG mode {mag_mode}");
            }
            {
                let conn = writer.lock_conn().unwrap();
                // Subject-only contigs must never acquire derived hit curves.
                assert_eq!(conn.query_row("SELECT count(*) FROM Contig_blob WHERE Contig_id IN (2,3)", [], |r| r.get::<_,i64>(0)).unwrap(), 0);
                let mut stmt = conn.prepare("SELECT CAST(Chunk_idx AS INTEGER),Data FROM Contig_blob_chunk WHERE Contig_id=1 AND Feature_id=? ORDER BY Chunk_idx").unwrap();
                let chunks = stmt.query_map(params![feature_name_to_id("hit_identity").unwrap()], |r| Ok((r.get::<_,i32>(0)?,r.get::<_,Vec<u8>>(1)?))).unwrap().collect::<duckdb::Result<Vec<_>>>().unwrap();
                let (_, values, metadata, _) = crate::blob::decode_sparse_from_chunks(&chunks).unwrap();
                assert_eq!(values.iter().copied().max(), Some(if mag_mode { 9800 } else { 9900 }));
                assert!(metadata.iter().all(|event| event.partner == Some(if mag_mode { 3 } else { 2 })));
            }
            writer.lock_conn().unwrap().execute("DELETE FROM Contig_blast_hits", []).unwrap();
            writer.write_intercontig_hit_features().unwrap();
            let remaining = writer.lock_conn().unwrap().query_row("SELECT count(*) FROM Contig_blob", [], |r| r.get::<_, i64>(0)).unwrap();
            assert_eq!(remaining, 0);
        }
    }

}

#[test]
fn sample_totals_survive_mag_updates_and_fall_back_for_external_bams() {
    let dir = tempfile::tempdir().unwrap();
    let mut writer = DbWriter::create(&dir.path().join("stats.db"), &[], &[], &[], true, true).unwrap();
    writer.fastq_stats.insert("paired".into(), crate::types::FastqStats {
        reads: 40_000_000, bases: 6_000_000_000, pairs: 20_000_000,
    });
    for name in ["paired", "external"] {
        let id = writer.insert_sample(name, "paired-short", 0, 0, false).unwrap();
        writer.update_sample_read_counts(id, 12, 9).unwrap();
    }
    let conn = writer.lock_conn().unwrap();
    let counts = |name: &str| -> (i64, i64, Option<i64>, Option<i64>) {
        conn.query_row("SELECT Number_of_reads, Number_of_mapped_reads, Number_of_bases, Number_of_pairs
                        FROM Sample WHERE Sample_name=?", [name],
            |r| Ok((r.get(0)?, r.get(1)?, r.get(2)?, r.get(3)?))).unwrap()
    };
    assert_eq!(counts("paired"), (40_000_000, 9, Some(6_000_000_000), Some(20_000_000)));
    assert_eq!(counts("external"), (12, 9, None, None));
}
