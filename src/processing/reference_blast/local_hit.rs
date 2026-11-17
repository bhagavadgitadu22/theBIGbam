//! Forgiving alignment fields shared by contig and MAG reference searches.
//! Global reference search deliberately retains its stricter parser.

use crate::types::RepeatsData;

pub(super) type InterHit = (String, String, i32, i32, i32, i32, f64);

pub(super) struct LocalAlignment {
    pident: f64,
    qstart: i32,
    qend: i32,
    sstart: i32,
    send: i32,
}

impl LocalAlignment {
    pub(super) fn parse(f: &[&str]) -> Option<Self> {
        if f.len() < 10 {
            return None;
        }
        Some(Self {
            pident: f[2].parse().unwrap_or(0.0),
            qstart: f[6].parse().unwrap_or(0),
            qend: f[7].parse().unwrap_or(0),
            sstart: f[8].parse().unwrap_or(0),
            send: f[9].parse().unwrap_or(0),
        })
    }

    pub(super) fn is_exact_self(&self) -> bool {
        self.qstart == self.sstart && self.qend == self.send
    }

    pub(super) fn repeat(&self, contig_name: String) -> RepeatsData {
        let Self {
            pident,
            qstart,
            qend,
            sstart,
            send,
        } = *self;
        RepeatsData {
            contig_name,
            position1: qstart,
            position2: qend,
            position1prime: sstart,
            position2prime: send,
            pident,
            is_direct: (qstart < qend && sstart < send) || (qstart > qend && sstart > send),
        }
    }

    pub(super) fn inter_hit(&self, query: String, subject: String) -> InterHit {
        (
            query,
            subject,
            self.qstart,
            self.qend,
            self.sstart,
            self.send,
            self.pident,
        )
    }
}
