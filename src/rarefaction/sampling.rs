use rand::Rng;

// Hypergeometric weights relative to the mode. Generating adjacent weights by
// recurrence avoids factorials, cancellation and O(library size) work for rare
// contigs. Each tail is decreasing, so stop at floating-point precision.
fn weights(n: u64, k: u64, draws: u64) -> impl Iterator<Item = (u64, f64)> {
    let mode = (((k + 1) as u128 * (draws + 1) as u128) / (n + 2) as u128) as u64;
    let failures = n - k;
    let left = (draws.saturating_sub(failures)..mode)
        .rev()
        .scan(1.0, move |w, x| {
            *w *= (x + 1) as f64 * (failures - (draws - x - 1)) as f64
                / ((k - x) as f64 * (draws - x) as f64);
            (*w > f64::EPSILON).then_some((x, *w))
        });
    let right = (mode..k.min(draws)).scan(1.0, move |w, x| {
        *w *= (k - x) as f64 * (draws - x) as f64
            / ((x + 1) as f64 * (failures - (draws - x) + 1) as f64);
        (*w > f64::EPSILON).then_some((x + 1, *w))
    });
    std::iter::once((mode, 1.0)).chain(left).chain(right)
}

pub(super) fn draw(rng: &mut impl Rng, n: u64, k: u64, draws: u64) -> u64 {
    if k == 0 || draws == 0 {
        return 0;
    }
    if n == draws || n == k {
        return k.min(draws);
    }
    if k == 1 {
        return u64::from(rng.gen_range(0..n) < draws);
    }
    let distribution = || weights(n, k, draws);
    let mass: f64 = distribution().map(|(_, w)| w).sum();
    let mut threshold = rng.gen::<f64>() * mass;
    let mut last = 0;
    for (x, w) in distribution() {
        last = x;
        threshold -= w;
        if threshold <= 0.0 {
            break;
        }
    }
    last
}

// D/A is the mean depth conditional on positive coverage. Solve
// lambda / (1 - exp(-lambda)) = D/A, then thin by the realized read fraction.
#[cfg(test)]
fn breadth(af: f64, depth: f64, q: f64) -> f64 {
    thin(af, fit(af, depth), q)
}

pub(super) fn thin(af: f64, lambda: f64, q: f64) -> f64 {
    if lambda == 0.0 || q == 0.0 || q == 1.0 {
        return af * q;
    }
    af * (-q * lambda).exp_m1() / (-lambda).exp_m1()
}

pub(super) fn fit(af: f64, depth: f64) -> f64 {
    if af == 0.0 {
        return 0.0;
    }
    let mean = depth / af;
    // At one read per covered base lambda tends to zero. Quantization of
    // stored depth and breadth may also put the ratio just below one.
    if mean <= 1.0 + 1e-9 {
        return 0.0;
    }
    // Both mean and 2(mean - 1) bound lambda from above. The latter
    // avoids slow convergence to the double root near depth one.
    let mut lambda = mean.min(2.0 * (mean - 1.0));
    if mean < 38.0 {
        for _ in 0..12 {
            let p = -(-lambda).exp_m1();
            let step = (lambda - mean * p) / (1.0 - mean * (-lambda).exp());
            lambda -= step;
            if step.abs() < 1e-12 {
                break;
            }
        }
    }
    lambda
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hypergeometric_distribution_and_support() {
        for n in 1..30 {
            for k in 0..=n {
                for draws in 0..=n {
                    let (mut mass, mut sum) = (0.0, 0.0);
                    for (x, w) in weights(n, k, draws) {
                        assert!(x <= draws.min(k) && draws - x <= n - k);
                        mass += w;
                        sum += w * x as f64;
                    }
                    assert!((sum / mass - (k * draws) as f64 / n as f64).abs() < 1e-10);
                }
            }
        }
        let distribution: Vec<_> = weights(5, 2, 3).collect();
        assert_eq!(distribution.len(), 3);
        for (x, w) in distribution {
            assert!((w - [1.0 / 6.0, 1.0, 0.5][x as usize]).abs() < 1e-12);
        }
    }

    #[test]
    fn thinning_preserves_observed_endpoints_and_poisson_expectation() {
        for d in [0.0001_f64, 0.1, 2., 10., 100.] {
            let a = -(-d).exp_m1();
            for q in [0., 0.1, 0.5, 1.] {
                assert!((breadth(a, d, q) + (-q * d).exp_m1()).abs() < 1e-10);
            }
        }
        assert_eq!(breadth(0.0, 0.0, 0.2), 0.);
        assert_eq!(breadth(0.3, 0.3, 0.2), 0.06);
        assert!(breadth(0.2, 2., 0.5) < 0.2);
    }
}
