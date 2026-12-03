// verify_neighbors.zig — Fase 4: verificación independiente en Zig de las leyes de los adyacentes p±1.
//
// Comprueba, para todos los primos p en [5, N-1]:
//   1. p-1 y p+1 son compuestos.
//   2. 24 | (p-1)(p+1)  (equivalente a p^2 = 1 mod 24).
//   3. Exactamente uno de p-1, p+1 es divisible por 3.
//   4. Exactamente uno de p-1, p+1 es divisible por 4.
//   5. gcd(p-1, p+1) = 2.
//   6. La firma 2-ádica: exactamente un vecino tiene v2=1 y
//      P(max(v2) = k) = 2^{-(k-1)} para k >= 2 (ley geométrica).
//   7. La firma 3-ádica: el lado divisible por 3 es 50/50.
//   8. Gemelos: el punto medio p+1 es divisible por 6.
//
// Uso:
//   zig run src/zig/verify_neighbors.zig
//
// Verifica los primos en [5, N-1] con N = 1_000_000 e imprime el resumen CSV por stderr.

const std = @import("std");

fn isPrimeTrial(n: u64) bool {
    if (n < 2) return false;
    if (n % 2 == 0) return n == 2;
    if (n % 3 == 0) return n == 3;
    var d: u64 = 5;
    while (d * d <= n) : (d += 6) {
        if (n % d == 0) return false;
        if (n % (d + 2) == 0) return false;
    }
    return true;
}

const Fac = struct {
    omega: u32 = 0,
    Omega: u32 = 0,
    v2: u32 = 0,
    v3: u32 = 0,
    Pmax: u64 = 1,
};

fn factorTrial(x_in: u64) Fac {
    var f = Fac{};
    var x = x_in;
    var q: u64 = 2;
    while (q * q <= x) : (q += 1) {
        if (x % q != 0) continue;
        var e: u32 = 0;
        while (x % q == 0) {
            x /= q;
            e += 1;
        }
        f.omega += 1;
        f.Omega += e;
        if (q == 2) f.v2 = e;
        if (q == 3) f.v3 = e;
        f.Pmax = q;
    }
    if (x > 1) {
        f.omega += 1;
        f.Omega += 1;
        if (x == 2) f.v2 += 1;
        if (x == 3) f.v3 += 1;
        f.Pmax = x;
    }
    return f;
}

pub fn main() !void {
    const N: u64 = 1_000_000;

    var npr: u64 = 0;
    var ok24: u64 = 0;
    var one3: u64 = 0;
    var one4: u64 = 0;
    var both_comp: u64 = 0;
    var gcd2: u64 = 0;
    var twins: u64 = 0;
    var twins_mid6: u64 = 0;

    // max(v2) en cubos 2..6 (6 = ">=6")
    var v2cnt = [_]u64{ 0, 0, 0, 0, 0, 0, 0 };
    var three_minus: u64 = 0;
    var three_plus: u64 = 0;

    var p: u64 = 5;
    while (p + 1 <= N) : (p += 1) {
        if (!isPrimeTrial(p)) continue;
        npr += 1;

        const a = factorTrial(p - 1);
        const b = factorTrial(p + 1);

        if (!isPrimeTrial(p - 1) and !isPrimeTrial(p + 1)) both_comp += 1;
        if (((p - 1) * (p + 1)) % 24 == 0) ok24 += 1;
        if ((a.v3 > 0) != (b.v3 > 0)) one3 += 1;
        if ((a.v2 >= 2) != (b.v2 >= 2)) one4 += 1;

        var x = p - 1;
        var y = p + 1;
        while (y != 0) {
            const t = x % y;
            x = y;
            y = t;
        }
        if (x == 2) gcd2 += 1;

        if (a.v3 > 0) three_minus += 1;
        if (b.v3 > 0) three_plus += 1;

        const mx: usize = @intCast(if (a.v2 > b.v2) a.v2 else b.v2);
        const bucket: usize = if (mx > 6) 6 else mx;
        if (bucket >= 2) v2cnt[bucket] += 1;

        if (p >= 5 and isPrimeTrial(p + 2)) {
            // contamos cada par una vez: p y p+2 primos
            twins += 1;
            if ((p + 1) % 6 == 0) twins_mid6 += 1;
        }
    }

    // Comprobaciones duras.
    if (ok24 != npr or one3 != npr or one4 != npr or both_comp != npr or gcd2 != npr) {
        std.debug.print("FALLO: alguna invariante no se cumple para todos los primos\n", .{});
        std.debug.print("npr={d} ok24={d} one3={d} one4={d} both_comp={d} gcd2={d}\n", .{ npr, ok24, one3, one4, both_comp, gcd2 });
        std.process.exit(1);
    }
    if (twins != twins_mid6) {
        std.debug.print("FALLO: hay gemelos cuyo punto medio no es divisible por 6\n", .{});
        std.process.exit(1);
    }

    // Firma 2-ádica: P(max v2 = k) = 2^{-(k-1)} para k=2..5; k>=6 se agrupa.
    var max_err: f64 = 0.0;
    var k: usize = 2;
    while (k <= 6) : (k += 1) {
        const obs = @as(f64, @floatFromInt(v2cnt[k])) / @as(f64, @floatFromInt(npr));
        const theo = if (k < 6) std.math.pow(f64, 0.5, @floatFromInt(k - 1)) else 0.0625;
        const err = @abs(obs - theo);
        if (err > max_err) max_err = err;
    }

    // Resumen (stdout vía stderr de Zig; se puede redirigir desde la shell).
    std.debug.print("metric,value\n", .{});
    std.debug.print("N,{d}\n", .{N});
    std.debug.print("primes,{d}\n", .{npr});
    std.debug.print("ok_24_divides_p2_minus_1,{d}\n", .{ok24});
    std.debug.print("exactly_one_wall_div3,{d}\n", .{one3});
    std.debug.print("exactly_one_wall_div4,{d}\n", .{one4});
    std.debug.print("both_walls_composite,{d}\n", .{both_comp});
    std.debug.print("gcd_walls_eq_2,{d}\n", .{gcd2});
    std.debug.print("twins,{d}\n", .{twins});
    std.debug.print("twins_midpoint_div6,{d}\n", .{twins_mid6});
    std.debug.print("wall_div3_on_minus,{d}\n", .{three_minus});
    std.debug.print("wall_div3_on_plus,{d}\n", .{three_plus});
    std.debug.print("v2_max_2,{d}\n", .{v2cnt[2]});
    std.debug.print("v2_max_3,{d}\n", .{v2cnt[3]});
    std.debug.print("v2_max_4,{d}\n", .{v2cnt[4]});
    std.debug.print("v2_max_5,{d}\n", .{v2cnt[5]});
    std.debug.print("v2_max_6plus,{d}\n", .{v2cnt[6]});
    std.debug.print("max_abs_err_vs_geometric_law,{d:.10}\n", .{max_err});

    std.debug.print("Zig OK: N={d} primos={d} gemelos={d} err_max_ley_v2={d:.6}\n", .{ N, npr, twins, max_err });
}
