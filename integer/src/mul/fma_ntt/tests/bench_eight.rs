use super::probes::*;
use super::*;

/// One timed pipeline of [`crossover_fma_ntt_8x192`].
enum Probe {
    Balanced(Plan),
    Chunked(ChunkedPlan),
}

/// The eight-prime pipelines' measured crossover against the routed
/// dispatch: same binary, interleaved rounds in rotating order,
/// per-pipeline exact scratch budgets, and every timed run checked
/// word-by-word against the first output. Reports the median and P90
/// of the timed rounds (`ROUNDS`, default 15, after 3 warmups).
///
/// `SHAPES` lists shapes in 64-bit words — `la` for two equal-length
/// (but distinct) operands, `laxlb` for a long x short pair; `FRESH=1`
/// moves the scratch allocation and the output zero-fill into the
/// timed region (production semantics). The default columns are the
/// routed plan and the eight-prime plan; unbalanced shapes add the
/// forced three- and four-prime chunked candidates.
///
/// `RUSTFLAGS="-C target-cpu=native" cargo test -p dashu-int --release --features fma-ntt --lib mul::fma_ntt::tests::bench_eight::crossover_fma_ntt_8x192 -- --ignored --nocapture --exact`
#[test]
#[ignore]
#[allow(clippy::let_underscore_must_use)]
fn crossover_fma_ntt_8x192() {
    use crate::memory::MemoryAllocation;
    use crate::mul::transform::TransformPlan;
    use crate::Sign::Positive;
    use std::hint::black_box;
    use std::time::Instant;

    let shapes: Vec<String> = std::env::var("SHAPES")
        .unwrap_or_else(|_| {
            "12000,16000,18000,24000,36000,48000,72000,4000x1000,8000x2000,16000x4000,\
             48000x12000,48000x8000"
                .into()
        })
        .split(',')
        .map(String::from)
        .collect();
    let rounds: usize = std::env::var("ROUNDS")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(15);
    let fresh = std::env::var_os("FRESH").is_some();

    let mut state = 0xAB_CD_12_34u64;
    let mut words = |n: usize, salt: u64| -> Vec<Word> {
        (0..n)
            .map(|i| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(salt);
                (state >> 11) ^ (i as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
            })
            .collect()
    };

    for shape in &shapes {
        let (la, lb) = match shape.split_once('x') {
            Some((x, y)) => (x.parse().unwrap(), y.parse().unwrap()),
            None => {
                let n = shape.parse().unwrap();
                (n, n)
            }
        };
        let (a, b) = (words(la, 23), words(lb, 29));
        // (label, plan, layout) in output order.
        let mut pipelines: Vec<(&str, Probe, alloc::alloc::Layout)> = Vec::new();
        let mut desc: Vec<String> = Vec::new();
        if la == lb {
            let routed =
                match crate::mul::transform::candidate(la, lb, crate::mul::transform::Op::Mul)
                    .expect("routed plan")
                {
                    TransformPlan::Fma(FmaPlan::Balanced(p)) => p,
                    other => panic!("routed to the wrong engine: {other:?}"),
                };
            desc.push(format!("routed k={} L={}", routed.packing.primes(), routed.len));
            pipelines.push((
                "routed",
                Probe::Balanced(routed),
                memory_requirement_plan(&routed, la + lb),
            ));
            match plan_eight_prime(la, lb, Op::Mul) {
                Some(p8) => {
                    desc.push(format!("8p L={}", p8.len));
                    pipelines.push((
                        "8p",
                        Probe::Balanced(p8),
                        memory_requirement_plan(&p8, la + lb),
                    ));
                }
                None => eprintln!("{shape}: no eight-prime plan"),
            }
        } else {
            let p2 = plan_chunked(la, lb).expect("2p chunked plan");
            desc.push(format!("routed2p W={} L={}", p2.chunk_words, p2.len));
            pipelines.push((
                "routed2p",
                Probe::Chunked(p2),
                memory_requirement_chunked_plan(&p2, la, lb),
            ));
            if let Some(p8) = plan_chunked_8(la, lb) {
                desc.push(format!("8p W={} L={}", p8.chunk_words, p8.len));
                pipelines.push((
                    "8p",
                    Probe::Chunked(p8),
                    memory_requirement_chunked_plan(&p8, la, lb),
                ));
            } else {
                eprintln!("{shape}: no whole-divisor 8p plan");
            }
            if let Some(p3) = plan_chunked_3_probe(la, lb) {
                desc.push(format!("3p64 W={} L={}", p3.chunk_words, p3.len));
                pipelines.push((
                    "3p64",
                    Probe::Chunked(p3),
                    memory_requirement_chunked_plan(&p3, la, lb),
                ));
            }
            if let Some(p4) = plan_chunked_4_probe(la, lb) {
                desc.push(format!("4p92 W={} L={}", p4.chunk_words, p4.len));
                pipelines.push((
                    "4p92",
                    Probe::Chunked(p4),
                    memory_requirement_chunked_plan(&p4, la, lb),
                ));
            }
        }
        let count = pipelines.len();
        let layouts: Vec<_> = pipelines.iter().map(|p| p.2).collect();
        // Per-pipeline exact budgets: production allocates each call's
        // own requirement, and a shared max-layout arena would tax the
        // smaller pipelines' timed region with a bigger zero-fill.
        let mut allocs: Vec<MemoryAllocation> =
            layouts.iter().map(|&l| MemoryAllocation::new(l)).collect();
        let mut times: Vec<Vec<u64>> = vec![vec![]; count];
        let mut expected: Vec<Word> = Vec::new();
        let mut c = vec![0 as Word; la + lb];
        // The frequency governor ramps with utilization: warm every
        // pipeline for a fixed *time* before timing, so short shapes
        // do not run inside the ramp-up.
        let warm_until = Instant::now() + std::time::Duration::from_millis(700);
        let mut round = 0usize;
        let mut timed = 0usize;
        while timed < rounds {
            for v in 0..count {
                let i = (round + v) % count;
                let mut scratch;
                let mut fresh_out;
                let start = Instant::now();
                let (mut memory, cout): (Memory, &mut [Word]) = if fresh {
                    scratch = MemoryAllocation::new(layouts[i]);
                    fresh_out = vec![0 as Word; la + lb];
                    (scratch.memory(), &mut fresh_out)
                } else {
                    c.fill(0);
                    (allocs[i].memory(), &mut c)
                };
                let st = if fresh { start } else { Instant::now() };
                let carry = match (&pipelines[i].1, pipelines[i].0) {
                    (Probe::Balanced(p), _) => {
                        add_signed_product(cout, Positive, &a, &b, p, &mut memory)
                    }
                    (Probe::Chunked(p), "routed2p") => {
                        add_signed_product_chunked(cout, Positive, &a, &b, p, &mut memory)
                    }
                    (Probe::Chunked(p), "8p") => {
                        add_signed_product_chunked_8(cout, Positive, &a, &b, p, &mut memory)
                    }
                    (Probe::Chunked(p), "3p64") => {
                        add_signed_product_chunked_3_probe(cout, Positive, &a, &b, p, &mut memory)
                    }
                    (Probe::Chunked(p), _) => {
                        add_signed_product_chunked_4_probe(cout, Positive, &a, &b, p, &mut memory)
                    }
                };
                let dt = st.elapsed().as_nanos() as u64;
                assert_eq!(carry, 0);
                black_box(&*cout);
                if expected.is_empty() {
                    expected = cout.to_vec();
                }
                assert!(*cout == expected, "mismatch {} {shape}", pipelines[i].0);
                if Instant::now() >= warm_until && round >= 3 {
                    times[i].push(dt);
                }
            }
            round += 1;
            if Instant::now() >= warm_until && round >= 3 {
                timed += 1;
            }
        }
        let medians: Vec<f64> = times
            .iter()
            .map(|t| {
                let mut t = t.clone();
                t.sort_unstable();
                t[rounds / 2] as f64 / 1e6
            })
            .collect();
        let p90s: Vec<f64> = times
            .iter()
            .map(|t| {
                let mut t = t.clone();
                t.sort_unstable();
                t[(rounds * 9 - 1) / 10] as f64 / 1e6
            })
            .collect();
        let cells: Vec<String> = pipelines
            .iter()
            .zip(&desc)
            .zip(&medians)
            .zip(&p90s)
            .map(|(((_, d), m), p90)| {
                format!("{} {:.3} ms (p90 {:.3}){:.1}%", d, m, p90, 100.0 * (m / medians[0] - 1.0))
            })
            .collect();
        println!("{shape} [{}]: {}", if fresh { "fresh" } else { "reuse" }, cells.join(" | "));
    }
}

/// End-to-end effect of routing a shape to the eight-prime pipelines
/// against today's dispatch (diagnostic): the timed regions are the
/// production calls themselves — `crate::mul::multiply` under its own
/// exact budget against the forced eight-prime plan under its exact
/// budget, allocation and zero-fill included — interleaved in rotating
/// order, median of `ROUNDS` (default 15) after a 0.7 s warm-up, and
/// every output checked against the dispatcher's. `SHAPES` as in
/// [`crossover_fma_ntt_8x192`].
///
/// `RUSTFLAGS="-C target-cpu=native" cargo test -p dashu-int --release --features fma-ntt --lib mul::fma_ntt::tests::bench_eight::crossover_fma_ntt_8x192_dispatch -- --ignored --nocapture --exact`
#[test]
#[ignore]
#[allow(clippy::let_underscore_must_use)]
fn crossover_fma_ntt_8x192_dispatch() {
    use crate::memory::MemoryAllocation;
    use crate::Sign::Positive;
    use std::hint::black_box;
    use std::time::{Duration, Instant};

    let shapes: Vec<String> = std::env::var("SHAPES")
        .unwrap_or_else(|_| "2000,3000,4000,5000,6000,7000,8000,9000,10000,11000".into())
        .split(',')
        .map(String::from)
        .collect();
    let rounds: usize = std::env::var("ROUNDS")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(15);
    let mut state = 0xAB_CD_12_34u64;
    let mut words = |n: usize, salt: u64| -> Vec<Word> {
        (0..n)
            .map(|i| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(salt);
                (state >> 11) ^ (i as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
            })
            .collect()
    };
    for shape in &shapes {
        let (la, lb) = match shape.split_once('x') {
            Some((x, y)) => (x.parse().unwrap(), y.parse().unwrap()),
            None => {
                let n = shape.parse().unwrap();
                (n, n)
            }
        };
        let (a, b) = (words(la, 23), words(lb, 29));
        let routed = crate::mul::transform::candidate(la, lb, crate::mul::transform::Op::Mul);
        let routed_desc = match &routed {
            None => "ladder".to_string(),
            Some(crate::mul::transform::TransformPlan::Fma(p)) => match p {
                FmaPlan::Balanced(p) => {
                    format!("fma k={} b={} L={}", p.packing.primes(), p.packing.bits(), p.len)
                }
                FmaPlan::Chunked(p) => {
                    format!("fma chunked b={} W={} L={}", p.packing.bits(), p.chunk_words, p.len)
                }
            },
            Some(_) => "ss".to_string(),
        };
        // The forced pipelines under their exact budgets: the two-prime
        // planner's (chunked where the shape is) and the eight-prime's.
        let chunked = crate::mul::transform::is_chunked(la, lb);
        let (hi, lo) = if la >= lb { (la, lb) } else { (lb, la) };
        let two = if chunked {
            plan_chunked(hi, lo)
                .map(|p| (Probe::Chunked(p), memory_requirement_chunked_plan(&p, hi, lo)))
        } else {
            plan(hi, lo, Op::Mul)
                .map(|p| (Probe::Balanced(p), memory_requirement_plan(&p, la + lb)))
        };
        let eight = if chunked {
            plan_chunked_8(hi, lo)
                .map(|p| (Probe::Chunked(p), memory_requirement_chunked_plan(&p, hi, lo)))
        } else {
            plan_eight_prime(hi, lo, Op::Mul)
                .map(|p| (Probe::Balanced(p), memory_requirement_plan(&p, la + lb)))
        };
        if eight.is_none() {
            println!("{shape}: no eight-prime plan");
            continue;
        }
        let describe = |probe: &Probe| match probe {
            Probe::Balanced(p) => {
                format!("k={} b={} L={}", p.packing.primes(), p.packing.bits(), p.len)
            }
            Probe::Chunked(p) => format!("b={} W={} L={}", p.packing.bits(), p.chunk_words, p.len),
        };
        let mut probes: Vec<(&str, (Probe, Layout))> = vec![("8p", eight.unwrap())];
        if let Some(two) = two {
            probes.insert(0, ("2p", two));
        }
        let dispatch_layout = crate::mul::memory_requirement_exact(la + lb, lb.min(la));
        let variants = 1 + probes.len();
        let mut times: Vec<Vec<u64>> = vec![vec![]; variants];
        let mut expected: Vec<Word> = Vec::new();
        let mut round = 0usize;
        let warm_until = Instant::now() + Duration::from_millis(700);
        while times[0].len() < rounds {
            for v in 0..variants {
                let i = (round + v) % variants;
                let mut c = vec![0 as Word; la + lb];
                let start = Instant::now();
                if i == 0 {
                    let mut alloc = MemoryAllocation::new(dispatch_layout);
                    crate::mul::multiply(&mut c, &a, &b, &mut alloc.memory());
                } else {
                    let (_, (probe, layout)) = &probes[i - 1];
                    let mut alloc = MemoryAllocation::new(*layout);
                    let memory = &mut alloc.memory();
                    let _ = match probe {
                        Probe::Balanced(p) => {
                            add_signed_product(&mut c, Positive, &a, &b, p, memory)
                        }
                        Probe::Chunked(p) if p.packing == Packing::Eight192 => {
                            add_signed_product_chunked_8(&mut c, Positive, &a, &b, p, memory)
                        }
                        Probe::Chunked(p) => {
                            add_signed_product_chunked(&mut c, Positive, &a, &b, p, memory)
                        }
                    };
                }
                let dt = start.elapsed().as_nanos() as u64;
                black_box(&c);
                if expected.is_empty() {
                    expected = c.clone();
                }
                let name = if i == 0 { "dispatch" } else { probes[i - 1].0 };
                assert!(c == expected, "mismatch {name} {shape}");
                if Instant::now() >= warm_until {
                    times[i].push(dt);
                }
            }
            round += 1;
        }
        let med = |t: &mut Vec<u64>| {
            t.sort_unstable();
            t[rounds / 2] as f64 / 1e6
        };
        let td = med(&mut times[0]);
        let mut line = format!("{shape}: dispatch [{routed_desc}] {td:.3} ms");
        for (i, (name, (probe, _))) in probes.iter().enumerate() {
            let t = med(&mut times[i + 1]);
            line.push_str(&format!(
                " | {name} [{}] {t:.3} ms ({:.1}%)",
                describe(probe),
                100.0 * (t / td - 1.0)
            ));
        }
        println!("{line}");
    }
}

/// Stage costs of the balanced pipelines (diagnostic): per prime, the
/// packing of both operands; the forward pair, pointwise product and
/// inverse (tables included); the residue export; then the
/// reconstruction over all primes. Medians of `ROUNDS` (default 11)
/// runs after 3 warmups, excluding the allocation and the final
/// accumulate; the product is checked against its first value. Not a
/// routing input — the whole-kernel probe above is.
///
/// `RUSTFLAGS="-C target-cpu=native" cargo test -p dashu-int --release --features fma-ntt --lib mul::fma_ntt::tests::bench_eight::crossover_fma_ntt_8x192_stages -- --ignored --nocapture --exact`
#[test]
#[ignore]
fn crossover_fma_ntt_8x192_stages() {
    use crate::mul::transform::TransformPlan;
    use std::hint::black_box;
    use std::time::Instant;

    let sides: Vec<usize> = std::env::var("SHAPES")
        .unwrap_or_else(|_| "12000,18000,24000,36000,48000,72000".into())
        .split(',')
        .map(|s| s.parse().unwrap())
        .collect();
    let rounds: usize = std::env::var("ROUNDS")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(11);
    let mut state = 0x5EED_8080_8080_8080u64;
    let mut words = |n: usize| -> Vec<Word> {
        (0..n)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(11);
                state
            })
            .collect()
    };
    for &n in &sides {
        let (a, b) = (words(n), words(n));
        let routed =
            match crate::mul::transform::candidate(n, n, crate::mul::transform::Op::Mul).unwrap() {
                TransformPlan::Fma(FmaPlan::Balanced(p)) => p,
                _ => panic!("routed to the wrong engine"),
            };
        let p8 = plan_eight_prime(n, n, Op::Mul).unwrap();
        for (name, plan) in [("default", routed), ("8p", p8)] {
            let (k, t, l) = (plan.packing.primes(), plan.t, plan.len);
            let mut x = vec![0.; l];
            let mut y = vec![0.; l];
            let mut w = vec![0.; ntt::table_scratch_len(l)];
            let mut res = vec![0u64; k * t];
            let mut prod = vec![0 as Word; 2 * n];
            let mut data: [Vec<u64>; 4] = Default::default();
            let mut expected: Vec<Word> = Vec::new();
            let warm_until = Instant::now() + std::time::Duration::from_millis(700);
            let mut rep = 0usize;
            let mut timed = 0usize;
            while timed < rounds {
                prod.fill(0);
                let mut ts = [0u64; 4];
                for pi in 0..k {
                    let f = FIELDS[pi];
                    let st = Instant::now();
                    pack_operand(&mut x, &a, plan.packing, l, f);
                    pack_operand(&mut y, &b, plan.packing, l, f);
                    ts[0] += st.elapsed().as_nanos() as u64;
                    let st = Instant::now();
                    ntt::forward_pair(&mut x, &mut y, l, f, OMEGAS[pi] as f64, &mut w);
                    ntt::pointwise_mul(&mut x, &y, l, f);
                    ntt::inverse(&mut x, l, f, OMEGA_INVS[pi] as f64, &mut w);
                    ts[1] += st.elapsed().as_nanos() as u64;
                    let st = Instant::now();
                    let out = &mut res[pi * t..(pi + 1) * t];
                    if k == 8 {
                        export_crt_residues(&x[..t], out, f, CRT_CI[pi]);
                    } else {
                        for (slot, &v) in out.iter_mut().zip(&x[..t]) {
                            *slot = f.to_u64(v);
                        }
                    }
                    ts[2] += st.elapsed().as_nanos() as u64;
                }
                let st = Instant::now();
                write_back(&res, t, plan.packing, &mut prod);
                ts[3] += st.elapsed().as_nanos() as u64;
                black_box(&prod);
                if expected.is_empty() {
                    expected = prod.clone();
                }
                assert!(prod == expected);
                if Instant::now() >= warm_until && rep >= 3 {
                    for i in 0..4 {
                        data[i].push(ts[i]);
                    }
                    timed += 1;
                }
                rep += 1;
            }
            let medians: Vec<f64> = data
                .iter()
                .map(|v| {
                    let mut v = v.clone();
                    v.sort_unstable();
                    v[rounds / 2] as f64 / 1e6
                })
                .collect();
            let total: f64 = medians.iter().sum();
            println!(
                "stages {n} {name} k={k} L={l} [pack, conv, export, crt] = {:.3?} ms (sum {total:.3})",
                medians
            );
        }
    }
}
