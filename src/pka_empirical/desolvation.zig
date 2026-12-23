//! Desolvation and burial weights ("Desolvation").

const std = @import("std");
const params_mod = @import("params.zig");
const sites = @import("sites.zig");

const Parameters = params_mod.Parameters;

pub const Burial = struct {
    /// Atom count N within the count radius.
    count: f64,
    /// Volume sum V.
    volume: f64,
};

const HeavyEntry = struct {
    x: f64,
    y: f64,
    z: f64,
    rel_vol: f64,
    residue_idx: u32,
    res_num: i32,
    chain_key: u32,
};

/// Count and volume sum around `center`, skipping atoms whose (residue
/// number, chain) equal those of `group_atom` (insertion code ignored). With
/// Q1 only atoms of the group atom's own residue are skipped. Virtual atoms
/// (Q3 C-terminal oxygen) never count.
pub fn burial(conf: *const sites.Conformation, group_atom: u32, center: sites.Vec, params: Parameters) Burial {
    const ga = conf.atoms.items[group_atom];
    const min2 = params.desolv_min_distance * params.desolv_min_distance;
    const min4 = min2 * min2;
    const vol_r2 = params.desolv_volume_radius * params.desolv_volume_radius;
    const cnt_r2 = params.desolv_count_radius * params.desolv_count_radius;
    var count: f64 = 0;
    var volume: f64 = 0;
    for (conf.atoms.items) |a| {
        if (!a.isHeavy() or a.virtual) continue;
        if (params.fixes.q1) {
            if (a.residue_idx == ga.residue_idx) continue;
        } else if (a.res_num == ga.res_num and a.chain_key == ga.chain_key) continue;
        const dx = a.pos.x - center.x;
        const dy = a.pos.y - center.y;
        const dz = a.pos.z - center.z;
        const d2 = dx * dx + dy * dy + dz * dz;
        if (d2 < vol_r2) {
            const d4 = d2 * d2;
            volume += params_mod.relativeVolume(sites.volumeClass(a)) / @max(min4, d4);
        }
        if (d2 < cnt_r2) count += 1;
    }
    return .{ .count = count, .volume = volume };
}

/// Burial weight w = clamp((N − 280) / (560 − 280), 0, 1).
pub fn weight(count: f64, params: Parameters) f64 {
    return std.math.clamp((count - params.buried_count_min) / (params.buried_count_max - params.buried_count_min), 0.0, 1.0);
}

/// Pair weight w₁₂ = clamp((N₁ + N₂ − 560) / (1120 − 560), 0, 1).
pub fn pairWeight(n1: f64, n2: f64, params: Parameters) f64 {
    const lo = 2.0 * params.buried_count_min;
    const hi = 2.0 * params.buried_count_max;
    return std.math.clamp((n1 + n2 - lo) / (hi - lo), 0.0, 1.0);
}

/// ΔpKa_desolv = q · (−13.0) · max(0, V − 0.0) · s, s = 1 − (1 − 0.25)(1 − w).
pub fn shift(q: f64, volume: f64, w: f64, params: Parameters) f64 {
    const s = 1.0 - (1.0 - params.surface_scale) * (1.0 - w);
    return q * params.desolv_prefactor * @max(0.0, volume - params.desolv_volume_offset) * s;
}

/// Fill count, weight and desolvation of every titratable group and ion.
/// Uses a precomputed heavy-atom table + 3D spatial grid with sqrt-free squared
/// distances (d^4 = (d^2)^2), falling back to a direct sqrt-free scan for small
/// conformations or huge bounding boxes.
pub fn apply(conf: *sites.Conformation, params: Parameters) void {
    const allocator = conf.allocator;
    const max_r = @max(params.desolv_volume_radius, params.desolv_count_radius);
    const vol_r2 = params.desolv_volume_radius * params.desolv_volume_radius;
    const cnt_r2 = params.desolv_count_radius * params.desolv_count_radius;
    const min2 = params.desolv_min_distance * params.desolv_min_distance;
    const min4 = min2 * min2;

    // Collect heavy non-virtual atoms once with precomputed relative volume.
    var heavy = std.ArrayListUnmanaged(HeavyEntry).empty;
    defer heavy.deinit(allocator);
    heavy.ensureTotalCapacity(allocator, conf.atoms.items.len) catch {
        applyFallback(conf, params);
        return;
    };

    var lo_x: f64 = std.math.inf(f64);
    var lo_y: f64 = std.math.inf(f64);
    var lo_z: f64 = std.math.inf(f64);
    var hi_x: f64 = -std.math.inf(f64);
    var hi_y: f64 = -std.math.inf(f64);
    var hi_z: f64 = -std.math.inf(f64);

    for (conf.atoms.items) |a| {
        if (!a.isHeavy() or a.virtual) continue;
        if (!std.math.isFinite(a.pos.x) or !std.math.isFinite(a.pos.y) or !std.math.isFinite(a.pos.z)) continue;
        lo_x = @min(lo_x, a.pos.x);
        lo_y = @min(lo_y, a.pos.y);
        lo_z = @min(lo_z, a.pos.z);
        hi_x = @max(hi_x, a.pos.x);
        hi_y = @max(hi_y, a.pos.y);
        hi_z = @max(hi_z, a.pos.z);
        heavy.appendAssumeCapacity(.{
            .x = a.pos.x,
            .y = a.pos.y,
            .z = a.pos.z,
            .rel_vol = params_mod.relativeVolume(sites.volumeClass(a)),
            .residue_idx = a.residue_idx,
            .res_num = a.res_num,
            .chain_key = a.chain_key,
        });
    }

    const n_heavy = heavy.items.len;
    if (n_heavy == 0) {
        applyFallback(conf, params);
        return;
    }

    // Build spatial grid (cell size 10 Å) when large enough to benefit.
    const cell_size: f64 = 10.0;
    const inv_cell: f64 = 1.0 / cell_size;
    const nx_f = @floor((hi_x - lo_x) * inv_cell) + 1.0;
    const ny_f = @floor((hi_y - lo_y) * inv_cell) + 1.0;
    const nz_f = @floor((hi_z - lo_z) * inv_cell) + 1.0;
    const can_grid = n_heavy >= 128 and
        nx_f <= 4096.0 and ny_f <= 4096.0 and nz_f <= 4096.0 and
        (nx_f * ny_f * nz_f) <= 2_000_000.0;

    if (!can_grid) {
        for (conf.groups.items) |*g| {
            if (!(g.isTitratable() or g.gtype == .ion)) continue;
            const ga = conf.atoms.items[g.group_atom];
            const c = g.center;
            var count: f64 = 0;
            var volume: f64 = 0;
            for (heavy.items) |h| {
                if (params.fixes.q1) {
                    if (h.residue_idx == ga.residue_idx) continue;
                } else if (h.res_num == ga.res_num and h.chain_key == ga.chain_key) continue;
                const dx = h.x - c.x;
                const dy = h.y - c.y;
                const dz = h.z - c.z;
                const d2 = dx * dx + dy * dy + dz * dz;
                if (d2 < vol_r2) {
                    const d4 = d2 * d2;
                    volume += h.rel_vol / @max(min4, d4);
                }
                if (d2 < cnt_r2) count += 1;
            }
            g.count = count;
            g.weight = weight(count, params);
            if (g.isTitratable()) g.desolvation = shift(g.q, volume, g.weight, params) * params.desolvation_scale.get(g.kind.?);
        }
        return;
    }

    const nx: usize = @intFromFloat(nx_f);
    const ny: usize = @intFromFloat(ny_f);
    const nz: usize = @intFromFloat(nz_f);
    const n_cells: usize = nx * ny * nz;
    const offsets = allocator.alloc(u32, n_cells + 1) catch {
        applyFallback(conf, params);
        return;
    };
    defer allocator.free(offsets);
    @memset(offsets, 0);

    for (heavy.items) |h| {
        const cx: usize = @min(nx - 1, @as(usize, @intFromFloat(@max(0.0, @floor((h.x - lo_x) * inv_cell)))));
        const cy: usize = @min(ny - 1, @as(usize, @intFromFloat(@max(0.0, @floor((h.y - lo_y) * inv_cell)))));
        const cz: usize = @min(nz - 1, @as(usize, @intFromFloat(@max(0.0, @floor((h.z - lo_z) * inv_cell)))));
        offsets[(cz * ny + cy) * nx + cx + 1] += 1;
    }
    for (0..n_cells) |i| offsets[i + 1] += offsets[i];

    // Reorder HeavyEntry directly into cell-contiguous layout for L1 cache locality.
    const sorted = allocator.alloc(HeavyEntry, n_heavy) catch {
        applyFallback(conf, params);
        return;
    };
    defer allocator.free(sorted);
    const cursor = allocator.alloc(u32, n_cells) catch {
        applyFallback(conf, params);
        return;
    };
    defer allocator.free(cursor);
    @memcpy(cursor, offsets[0..n_cells]);

    for (heavy.items) |h| {
        const cx: usize = @min(nx - 1, @as(usize, @intFromFloat(@max(0.0, @floor((h.x - lo_x) * inv_cell)))));
        const cy: usize = @min(ny - 1, @as(usize, @intFromFloat(@max(0.0, @floor((h.y - lo_y) * inv_cell)))));
        const cz: usize = @min(nz - 1, @as(usize, @intFromFloat(@max(0.0, @floor((h.z - lo_z) * inv_cell)))));
        const cell = (cz * ny + cy) * nx + cx;
        sorted[cursor[cell]] = h;
        cursor[cell] += 1;
    }

    const r_steps: i64 = @intFromFloat(@ceil(max_r * inv_cell));
    const nx_i: i64 = @intCast(nx);
    const ny_i: i64 = @intCast(ny);
    const nz_i: i64 = @intCast(nz);

    for (conf.groups.items) |*g| {
        if (!(g.isTitratable() or g.gtype == .ion)) continue;
        const ga = conf.atoms.items[g.group_atom];
        const c = g.center;
        const qx: i64 = @intFromFloat(@floor((c.x - lo_x) * inv_cell));
        const qy: i64 = @intFromFloat(@floor((c.y - lo_y) * inv_cell));
        const qz: i64 = @intFromFloat(@floor((c.z - lo_z) * inv_cell));
        const x0: i64 = @max(0, qx - r_steps);
        const x1: i64 = @min(nx_i - 1, qx + r_steps);
        const y0: i64 = @max(0, qy - r_steps);
        const y1: i64 = @min(ny_i - 1, qy + r_steps);
        const z0: i64 = @max(0, qz - r_steps);
        const z1: i64 = @min(nz_i - 1, qz + r_steps);

        var count: f64 = 0;
        var volume: f64 = 0;
        if (x0 <= x1 and y0 <= y1 and z0 <= z1) {
            var cz = z0;
            while (cz <= z1) : (cz += 1) {
                const cz_off = @as(usize, @intCast(cz)) * ny;
                var cy = y0;
                while (cy <= y1) : (cy += 1) {
                    const row_start = (cz_off + @as(usize, @intCast(cy))) * nx;
                    const start = offsets[row_start + @as(usize, @intCast(x0))];
                    const end = offsets[row_start + @as(usize, @intCast(x1)) + 1];
                    for (sorted[start..end]) |h| {
                        if (params.fixes.q1) {
                            if (h.residue_idx == ga.residue_idx) continue;
                        } else if (h.res_num == ga.res_num and h.chain_key == ga.chain_key) continue;
                        const dx = h.x - c.x;
                        const dy = h.y - c.y;
                        const dz = h.z - c.z;
                        const d2 = dx * dx + dy * dy + dz * dz;
                        if (d2 < vol_r2) {
                            const d4 = d2 * d2;
                            volume += h.rel_vol / @max(min4, d4);
                        }
                        if (d2 < cnt_r2) count += 1;
                    }
                }
            }
        }
        g.count = count;
        g.weight = weight(count, params);
        if (g.isTitratable()) g.desolvation = shift(g.q, volume, g.weight, params) * params.desolvation_scale.get(g.kind.?);
    }
}

fn applyFallback(conf: *sites.Conformation, params: Parameters) void {
    for (conf.groups.items) |*g| {
        if (!(g.isTitratable() or g.gtype == .ion)) continue;
        const b = burial(conf, g.group_atom, g.center, params);
        g.count = b.count;
        g.weight = weight(b.count, params);
        if (g.isTitratable()) g.desolvation = shift(g.q, b.volume, g.weight, params) * params.desolvation_scale.get(g.kind.?);
    }
}

const testing = std.testing;

test "burial weight and pair weight clamp linearly" {
    const p = Parameters{};
    try testing.expectEqual(@as(f64, 0), weight(100, p));
    try testing.expectEqual(@as(f64, 0.5), weight(420, p));
    try testing.expectEqual(@as(f64, 1), weight(900, p));
    // (300 + 400 − 560) / 560 = 0.25
    try testing.expectEqual(@as(f64, 0.25), pairWeight(300, 400, p));
}

test "desolvation shift by hand" {
    const p = Parameters{};
    // Acid, V = 0.1, w = 0.5: s = 1 − 0.75·0.5 = 0.625; shift = −1·−13·0.1·0.625
    try testing.expectApproxEqAbs(@as(f64, 0.8125), shift(-1, 0.1, 0.5, p), 1e-12);
    // Base on the surface: s = 0.25; shift = 1·−13·0.2·0.25 = −0.65
    try testing.expectApproxEqAbs(@as(f64, -0.65), shift(1, 0.2, 0, p), 1e-12);
}

test "Q1: same-residue exclusion compares the full residue identity" {
    var conf = sites.Conformation{ .allocator = testing.allocator };
    defer conf.deinit();
    // Group atom in residue 0 (number 1); an oxygen 3 Å away in residue 1
    // with the same number and chain (an insertion-code variant).
    try conf.atoms.append(testing.allocator, .{ .pos = .{ .x = 0, .y = 0, .z = 0 }, .element = .o, .residue_idx = 0, .chain_key = 0, .res_num = 1, .order = 0 });
    try conf.atoms.append(testing.allocator, .{ .pos = .{ .x = 3, .y = 0, .z = 0 }, .element = .o, .residue_idx = 1, .chain_key = 0, .res_num = 1, .order = 1 });
    const center = sites.Vec{ .x = 0, .y = 0, .z = 0 };
    // Parity: the variant shares (number, chain) and is skipped.
    try testing.expectEqual(@as(f64, 0), burial(&conf, 0, center, .{}).count);
    // Q1: it is another residue and counts, with volume 1.00 / 3⁴.
    const b = burial(&conf, 0, center, .{ .fixes = .{ .q1 = true } });
    try testing.expectEqual(@as(f64, 1), b.count);
    try testing.expectApproxEqAbs(1.0 / 81.0, b.volume, 1e-15);
}

test "volume sum uses relative volumes and the 2.75 Å floor" {
    var conf = sites.Conformation{ .allocator = testing.allocator };
    defer conf.deinit();
    const p = Parameters{};
    // Group atom (residue 1), a CA 2.0 Å away (floored to 2.75), a side-chain
    // carbon 4 Å away, an oxygen in the group's own residue number (skipped)
    // and a nitrogen 16 Å away (volume only).
    const atoms = [_]sites.Atom{
        .{ .pos = .{ .x = 0, .y = 0, .z = 0 }, .element = .o, .residue_idx = 0, .chain_key = 0, .res_num = 1, .order = 0 },
        .{ .pos = .{ .x = 2, .y = 0, .z = 0 }, .element = .c, .name = .{ 'C', 'A', ' ', ' ' }, .name_len = 2, .residue_idx = 1, .chain_key = 0, .res_num = 2, .order = 1 },
        .{ .pos = .{ .x = 0, .y = 4, .z = 0 }, .element = .c, .name = .{ 'C', 'B', ' ', ' ' }, .name_len = 2, .residue_idx = 1, .chain_key = 0, .res_num = 2, .order = 2 },
        .{ .pos = .{ .x = 0, .y = 0, .z = 1.5 }, .element = .o, .residue_idx = 0, .chain_key = 0, .res_num = 1, .order = 3 },
        .{ .pos = .{ .x = 16, .y = 0, .z = 0 }, .element = .n, .residue_idx = 2, .chain_key = 0, .res_num = 3, .order = 4 },
    };
    try conf.atoms.appendSlice(testing.allocator, &atoms);
    const b = burial(&conf, 0, .{ .x = 0, .y = 0, .z = 0 }, p);
    try testing.expectEqual(@as(f64, 2), b.count);
    const expected = 1.40 / std.math.pow(f64, 2.75, 4) + 2.64 / 256.0 + 1.06 / std.math.pow(f64, 16, 4);
    try testing.expectApproxEqAbs(expected, b.volume, 1e-15);
}
