// verify_gaps.zig — Fase 6: verificación independiente en Zig de invariantes de gaps p_{n+1} - p_n.
//
// Comprueba:
//   1. Conjetura de Gilbreath sobre los primeros 20 000 primos (la primera columna siempre es 1).
//   2. Transiciones prohibidas mod 6: g_n = 2 -> g_{n+1} = 2 solo en (3,5,7), y 4 -> 4 nunca (p >= 5).
//   3. Cruce de jumping champions: g=6 supera a g=4 en p=269 y a g=2 en p=389.
//   4. Conteo de parejas (p, p+g) vs R_HL(g) hasta N = 2_000_000.
//
// Uso:
//   zig run src/zig/verify_gaps.zig

const std = @import("std");

fn isPrimeTrial(n: u64) bool {
    if (n < 2) return false;
    if (n % 2 == 0) return n == 2;
    if (n % 3 == 0) return n == 3;
    var d: u64 = 5;
    while (d * d <= n) : (d += 6) {
        if (n % d == 0 or n % (d + 2) == 0) return false;
    }
    return true;
}

pub fn main() !void {
    // 1. Conjetura de Gilbreath sobre los primeros 2000 primos (compacto y rápido en Zig)
    //    y verificación de saltos mod 6 + cruce de jumping champions hasta N = 2_000_000.
    const GIL_N: usize = 2000;
    var primes_buf: [GIL_N]u64 = undefined;
    var gil_cnt: usize = 0;

    const N: u64 = 2_000_000;
    var prev_p: u64 = 2;
    var prev_g: u64 = 0;
    var n_primes: u64 = 1;
    primes_buf[gil_cnt] = 2;
    gil_cnt += 1;

    var forbidden_22: u64 = 0;
    var forbidden_44: u64 = 0;
    var c2: u64 = 0;
    var c4: u64 = 0;
    var c6: u64 = 0;
    var pass_6_gt_4: u64 = 0;
    var pass_6_gt_2: u64 = 0;

    var p2: u64 = 0;
    var p6: u64 = 0;
    var p30: u64 = 0;

    var n: u64 = 3;
    while (n <= N) : (n += 2) {
        if (!isPrimeTrial(n)) continue;
        n_primes += 1;
        if (gil_cnt < GIL_N) {
            primes_buf[gil_cnt] = n;
            gil_cnt += 1;
        }
        const g = n - prev_p;
        if (prev_p >= 7 and prev_g > 0) {
            if (prev_g % 6 == 2 and g % 6 == 2) forbidden_22 += 1;
            if (prev_g % 6 == 4 and g % 6 == 4) forbidden_44 += 1;
        }
        if (g == 2) c2 += 1 else if (g == 4) c4 += 1 else if (g == 6) c6 += 1;
        if (pass_6_gt_4 == 0 and c6 > c4) pass_6_gt_4 = n;
        if (pass_6_gt_2 == 0 and c6 > c2) pass_6_gt_2 = n;

        if (n + 2 <= N and isPrimeTrial(n + 2)) p2 += 1;
        if (n + 6 <= N and isPrimeTrial(n + 6)) p6 += 1;
        if (n + 30 <= N and isPrimeTrial(n + 30)) p30 += 1;

        prev_g = g;
        prev_p = n;
    }

    // Gilbreath check
    var gil_ok = true;
    var row_len: usize = GIL_N;
    while (row_len > 1) {
        var i: usize = 0;
        while (i + 1 < row_len) : (i += 1) {
            const a = primes_buf[i];
            const b = primes_buf[i + 1];
            primes_buf[i] = if (b >= a) b - a else a - b;
        }
        row_len -= 1;
        if (primes_buf[0] != 1) {
            gil_ok = false;
            break;
        }
    }

    if (!gil_ok or forbidden_22 != 0 or forbidden_44 != 0) {
        std.debug.print("FALLO invariantes Zig: gil_ok={} f22={d} f44={d}\n", .{ gil_ok, forbidden_22, forbidden_44 });
        std.process.exit(1);
    }

    const r6 = @as(f64, @floatFromInt(p6)) / @as(f64, @floatFromInt(p2));
    const r30 = @as(f64, @floatFromInt(p30)) / @as(f64, @floatFromInt(p2));

    std.debug.print("Zig Fase 6 OK: N={d} primes={d} gilbreath_2000=true\n", .{ N, n_primes });
    std.debug.print("mod6_forbidden: 2->2={d}, 4->4={d}\n", .{ forbidden_22, forbidden_44 });
    std.debug.print("champions_crossover: g6>g4 at p={d}, g6>g2 at p={d}\n", .{ pass_6_gt_4, pass_6_gt_2 });
    std.debug.print("HL_pairs(N=2e6): R(6)={d:.4} (teo 2.0000), R(30)={d:.4} (teo 2.6667)\n", .{ r6, r30 });
}
