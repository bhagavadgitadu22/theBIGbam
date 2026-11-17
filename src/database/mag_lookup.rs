//! Read MAG membership and offsets from the run database.

use crate::db::DbWriter;
use anyhow::Result;
use std::collections::HashMap;

pub fn build_mag_member_lookup(db_writer: &DbWriter) -> Result<crate::types::MagMemberLookup> {
    if !db_writer.is_mag_mode() {
        return Ok(HashMap::new());
    }
    let conn = db_writer.lock_conn()?;
    let mut stmt = conn.prepare(
        "SELECT c.Contig_name, m.MAG_name, mca.MAG_id, mca.Offset_in_MAG,
                mag_len.MAG_length
         FROM MAG_contigs_association mca
         JOIN Contig c ON c.Contig_id = mca.Contig_id
         JOIN MAG m ON m.MAG_id = mca.MAG_id
         JOIN (
             SELECT mca2.MAG_id, SUM(c2.Contig_length) AS MAG_length
             FROM MAG_contigs_association mca2
             JOIN Contig c2 ON c2.Contig_id = mca2.Contig_id
             GROUP BY mca2.MAG_id
         ) mag_len ON mag_len.MAG_id = mca.MAG_id",
    )?;
    let rows = stmt.query_map([], |r| {
        Ok((
            r.get::<_, String>(0)?,
            r.get::<_, String>(1)?,
            r.get::<_, i64>(2)?,
            r.get::<_, i64>(3)?,
            r.get::<_, i64>(4)?,
        ))
    })?;
    let mut out = HashMap::new();
    for row in rows {
        let (contig_name, mag_name, mag_id, offset, mag_length) = row?;
        out.insert(
            contig_name,
            (mag_name, mag_id, offset as u32, mag_length as u32),
        );
    }
    Ok(out)
}
