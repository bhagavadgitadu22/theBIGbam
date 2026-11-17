use super::*;
use crate::blob::{
    codec::{compress_varints, decode_integer_payload, take_encoding_error, varint_encode},
    decode_dense_from_chunks, decode_sparse_from_chunks_bounded, encode_dense_blob,
    encode_sparse_blob, ValueScale,
};

fn integers(values: &[i32], delta: bool) -> Vec<u8> {
    compress_varints(values.iter().copied(), delta)
}

fn sparse_frame(count: u32, positions: &[u8], values: &[u8]) -> Vec<u8> {
    let mut bytes = count.to_le_bytes().to_vec();
    for frame in [positions, values] {
        bytes.extend_from_slice(&(frame.len() as u32).to_le_bytes());
        bytes.extend_from_slice(frame);
    }
    bytes.push(0);
    bytes
}

#[test]
fn shared_integer_contract_fixtures() {
    for line in include_str!("../../../tests/fixtures/blob_decoder_contract.tsv").lines() {
        if line.starts_with('#') || line.is_empty() {
            continue;
        }
        let fields: Vec<_> = line.split('\t').collect();
        let bytes: Vec<_> = if fields[3] == "-" {
            Vec::new()
        } else {
            (0..fields[3].len())
                .step_by(2)
                .map(|i| u8::from_str_radix(&fields[3][i..i + 2], 16).unwrap())
                .collect()
        };
        let result =
            decode_integer_payload(&bytes, Some(fields[2].parse().unwrap()), fields[1] == "1");
        if fields[4] == "error" {
            assert!(result.is_err(), "{}", fields[0]);
        } else {
            let expected: Vec<i32> = if fields[4] == "-" {
                Vec::new()
            } else {
                fields[4].split(',').map(|v| v.parse().unwrap()).collect()
            };
            assert_eq!(result.unwrap(), expected, "{}", fields[0]);
        }
    }
}

#[test]
fn dense_frames_enforce_counts_and_arithmetic() {
    let values = [0, i32::MAX, 0, i32::MIN, -1];
    let data = integers(&values, true);
    assert_eq!(
        decode_dense_chunk(&data, Some(values.len())).unwrap(),
        values
    );
    assert_eq!(
        decode_dense_from_chunks(&[(0, data.clone())], 5).unwrap(),
        values
    );
    assert!(decode_dense_chunk(&data, Some(4)).is_err());
    assert!(decode_dense_chunk(&data, Some(6)).is_err());
    assert!(decode_dense_chunk(b"bad-zstd", None).is_err());
    let empty = integers(&[], true);
    assert!(decode_dense_chunk(&empty, Some(0)).unwrap().is_empty());
    assert!(decode_dense_chunk(&[], None).is_err());
    let _ = take_encoding_error();
    let encoded = encode_dense_blob(&[i32::MIN, i32::MAX], ValueScale::Raw, 2);
    assert!(encoded.ensure_valid().is_err());
}

#[test]
fn sparse_frames_reject_every_truncated_prefix_and_trailing_bytes() {
    let positions = integers(&[1, 3], true);
    let values = integers(&[2, -4], false);
    let data = sparse_frame(2, &positions, &values);
    for length in 0..data.len() {
        assert!(
            decode_sparse_chunk(&data[..length], None, None).is_err(),
            "prefix {length}"
        );
    }
    let chunk = decode_sparse_chunk(&data, Some(0), Some(4)).unwrap();
    assert_eq!(chunk.positions, [1, 3]);
    assert_eq!(chunk.values, [2, -4]);
    let decoded = decode_sparse_from_chunks_bounded(&[(0, data.clone())], Some(4)).unwrap();
    assert_eq!(decoded.0, chunk.positions);
    assert_eq!(decoded.1, chunk.values);
    let mut trailing = data.clone();
    trailing.push(0);
    assert!(decode_sparse_chunk(&trailing, None, None).is_err());
    assert!(decode_sparse_chunk(&data, Some(1), None).is_err());
    assert!(decode_sparse_chunk(&data, None, Some(3)).is_err());
    assert!(decode_sparse_chunk(&sparse_frame(3, &positions, &values), None, None).is_err());
    assert!(decode_sparse_chunk(
        &sparse_frame(2, &positions, &integers(&[2], false)),
        None,
        None
    )
    .is_err());
}

#[test]
fn sparse_empty_positions_and_metadata_are_validated() {
    assert!(decode_sparse_chunk(&0u32.to_le_bytes(), None, None)
        .unwrap()
        .positions
        .is_empty());
    assert!(decode_sparse_chunk(&[0, 0, 0, 0, 0], None, None).is_err());
    for positions in [vec![-1], vec![3, 1]] {
        let frame = sparse_frame(
            positions.len() as u32,
            &integers(&positions, true),
            &integers(&vec![1; positions.len()], false),
        );
        assert!(decode_sparse_chunk(&frame, None, None).is_err());
    }
    // Equal positions are valid: interval endpoints can share a coordinate.
    let encoded = encode_sparse_blob(
        &[2, 2],
        &[3, 4],
        Some(&[EventMeta::default(), EventMeta::default()]),
        MetadataFlags {
            has_stats: true,
            ..Default::default()
        },
        ValueScale::Raw,
        10,
    );
    assert!(encoded.ensure_valid().is_ok());
    let data = &encoded.chunks[0];
    assert_eq!(
        decode_sparse_chunk(data, Some(0), Some(10))
            .unwrap()
            .positions,
        [2, 2]
    );
    let mut broken = data.clone();
    broken.pop();
    assert!(decode_sparse_chunk(&broken, None, None).is_err());
    let mut unknown = sparse_frame(1, &integers(&[1], true), &integers(&[2], false));
    *unknown.last_mut().unwrap() = 0x80;
    assert!(decode_sparse_chunk(&unknown, None, None).is_err());
}

#[test]
fn invalid_indices_and_unrepresentable_sparse_input_fail() {
    let data = integers(&[1], true);
    assert!(decode_dense_from_chunks(&[(-1, data.clone())], 1).is_err());
    assert!(decode_dense_from_chunks(&[(1, data.clone())], 1).is_err());
    assert!(decode_dense_from_chunks(&[(0, data.clone()), (0, data)], 1).is_err());
    for positions in [vec![3, 1], vec![i32::MAX as u32 + 1]] {
        let encoded = encode_sparse_blob(
            &positions,
            &vec![1; positions.len()],
            None,
            MetadataFlags::default(),
            ValueScale::Raw,
            u32::MAX,
        );
        assert!(encoded.ensure_valid().is_err());
    }
    assert!(encode_sparse_blob(
        &[10],
        &[1],
        None,
        MetadataFlags::default(),
        ValueScale::Raw,
        10
    )
    .ensure_valid()
    .is_err());
    // Decompressed integers fit u32 but their signed deltas overflow cumulatively.
    let bytes = varint_encode(&[u32::MAX - 1, 2]);
    let frame = super::super::zstd_compress(&bytes);
    assert!(decode_dense_chunk(&frame, Some(2)).is_err());
}

#[test]
fn dense_smoothing_uses_wide_intermediate_arithmetic() {
    for expected in [
        vec![i32::MIN, i32::MIN],
        vec![i32::MAX, i32::MAX],
        vec![i32::MIN, i32::MAX],
    ] {
        let mut actual = expected.clone();
        crate::blob::smooth_dense_values(&mut actual, 100.0);
        assert_eq!(actual, expected);
    }
}
