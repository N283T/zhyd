//! Scoring infrastructure for the optimization engine.
//! Contains ScoreContext, pair-scoring functions, and mover-level scoring.
//! Separated from optimizer.zig to keep each file focused and within size limits.

const std = @import("std");
const Allocator = std.mem.Allocator;
const math_mod = @import("../math.zig");
const Vec3 = math_mod.Vec3;
const model_mod = @import("../model.zig");
const Model = model_mod.Model;
const Atom = model_mod.Atom;
const CellList = model_mod.CellList;
const mover_mod = @import("mover.zig");
const Mover = mover_mod.Mover;
const scorer_mod = @import("scorer.zig");
const element = @import("../element.zig");
const exclusion_mod = @import("exclusion.zig");

pub const ScoreContext = struct {
    cell_list: ?CellList,
    static_positions: []math_mod.Vec3(f32),
    static_atom_indices: []u32,
    /// VDW radii for static atoms (parallel to static_positions).
    static_radii: []f32,
    /// AtomFlags for static atoms (parallel to static_positions).
    static_flags: []element.AtomFlags,
    /// Altloc for static atoms (parallel to static_positions).
    static_altlocs: []u8,
    /// Maximum VDW radius among static atoms (for tight per-atom query radii).
    max_static_radius: f32,
    /// Mean position of each mover's atoms across all its orientations.
    mover_centroids: []math_mod.Vec3(f32),
    /// Bounding radius of each mover: max distance from centroid to any orientation position.
    mover_radii: []f32,
    /// VDW radii for mover-controlled atoms, indexed directly by atom index.
    /// Only entries for atoms belonging to movers are populated; others are undefined.
    /// Length equals the total number of atoms in the model.
    /// VDW radii are immutable after placement, so this cache is always valid.
    mover_atom_radii: []f32,
    /// Altloc for mover-controlled atoms, indexed directly by atom index.
    mover_atom_altlocs: []u8,
    /// Movers that pass the centroid early-exit test against each mover, in
    /// ascending index order: `mover_neighbors[mover_neighbor_offsets[i]..mover_neighbor_offsets[i + 1]]`.
    /// Precomputed so that scoring a mover does not scan every mover in the model.
    mover_neighbor_offsets: []u32,
    mover_neighbors: []u32,
    /// Atoms within three bonds of each mover atom, left out of its score.
    exclusions: exclusion_mod.Exclusions,

    pub fn neighborsOf(self: *const ScoreContext, mover_idx: u32) []const u32 {
        return self.mover_neighbors[self.mover_neighbor_offsets[mover_idx]..self.mover_neighbor_offsets[mover_idx + 1]];
    }

    pub fn deinit(self: *ScoreContext, allocator: Allocator) void {
        if (self.cell_list) |*cl| cl.deinit();
        allocator.free(self.static_positions);
        allocator.free(self.static_atom_indices);
        allocator.free(self.static_radii);
        allocator.free(self.static_flags);
        allocator.free(self.static_altlocs);
        allocator.free(self.mover_centroids);
        allocator.free(self.mover_radii);
        allocator.free(self.mover_atom_radii);
        allocator.free(self.mover_atom_altlocs);
        allocator.free(self.mover_neighbor_offsets);
        allocator.free(self.mover_neighbors);
        self.exclusions.deinit(allocator);
    }
};

/// Build a ScoreContext from the current model state.
/// Partitions atoms into static (non-mover) and mover-controlled sets,
/// builds a CellList spatial index over static atoms, and computes
/// per-mover centroids and bounding radii for early-exit distance tests.
pub fn buildScoreContext(
    allocator: Allocator,
    movers: []const Mover,
    atoms: []const Atom,
) !ScoreContext {
    // Mark mover-controlled atoms (temporary, freed before return).
    const moved_atoms = try allocator.alloc(bool, atoms.len);
    defer allocator.free(moved_atoms);
    @memset(moved_atoms, false);
    for (movers) |m| {
        for (m.atom_indices) |ai| {
            if (ai == Mover.ABSENT_IDX) continue;
            // Debug-only: verify mover atom indices are disjoint across movers.
            if (std.debug.runtime_safety and moved_atoms[ai]) {
                std.debug.panic("mover atom index {d} appears in multiple movers", .{ai});
            }
            moved_atoms[ai] = true;
        }
    }

    var static_count: usize = 0;
    for (moved_atoms) |is_moved| {
        if (!is_moved) static_count += 1;
    }

    const static_positions = try allocator.alloc(math_mod.Vec3(f32), static_count);
    errdefer allocator.free(static_positions);
    const static_atom_indices = try allocator.alloc(u32, static_count);
    errdefer allocator.free(static_atom_indices);
    const static_radii = try allocator.alloc(f32, static_count);
    errdefer allocator.free(static_radii);
    const static_flags = try allocator.alloc(element.AtomFlags, static_count);
    errdefer allocator.free(static_flags);
    const static_altlocs = try allocator.alloc(u8, static_count);
    errdefer allocator.free(static_altlocs);

    var out_i: usize = 0;
    var max_static_radius: f32 = 0.0;
    for (atoms, 0..) |a, i| {
        if (moved_atoms[i]) continue;
        static_positions[out_i] = a.pos;
        static_atom_indices[out_i] = @intCast(i);
        static_radii[out_i] = a.vdw_radius;
        static_flags[out_i] = a.flags;
        static_altlocs[out_i] = a.altloc;
        if (a.vdw_radius > max_static_radius) max_static_radius = a.vdw_radius;
        out_i += 1;
    }

    // Build SoA VDW radii and altloc caches for mover-controlled atoms.
    const mover_atom_radii = try allocator.alloc(f32, atoms.len);
    errdefer allocator.free(mover_atom_radii);
    const mover_atom_altlocs = try allocator.alloc(u8, atoms.len);
    errdefer allocator.free(mover_atom_altlocs);
    for (movers) |m| {
        for (m.atom_indices) |ai| {
            if (ai == Mover.ABSENT_IDX) continue;
            mover_atom_radii[ai] = atoms[ai].vdw_radius;
            mover_atom_altlocs[ai] = atoms[ai].altloc;
        }
    }

    // CellList with 3.5 A cells (matches typical H interaction reach ~3.4 A so
    // H queries scan 27 small cells instead of huge 5 A cells).
    var cell_list: ?CellList = CellList.init(allocator, static_positions, 3.5) catch |err| blk: {
        switch (err) {
            error.GridTooLarge, error.NonFiniteCoordinate => {
                std.log.warn("CellList init failed ({s}) for static atoms; falling back to pairwise scoring", .{@errorName(err)});
                break :blk null;
            },
            error.OutOfMemory => return err,
        }
    };
    errdefer if (cell_list) |*cl| cl.deinit();

    // Reorder static SoA arrays into cell-contiguous order so direct cell scans
    // read sequential memory with zero scratch-buffer overhead or indirect gathers.
    if (cell_list) |*cl| {
        const order = cl.atom_indices;
        const pos_sorted = try allocator.alloc(math_mod.Vec3(f32), static_count);
        errdefer allocator.free(pos_sorted);
        const idx_sorted = try allocator.alloc(u32, static_count);
        errdefer allocator.free(idx_sorted);
        const rad_sorted = try allocator.alloc(f32, static_count);
        errdefer allocator.free(rad_sorted);
        const flg_sorted = try allocator.alloc(element.AtomFlags, static_count);
        errdefer allocator.free(flg_sorted);
        const alt_sorted = try allocator.alloc(u8, static_count);
        errdefer allocator.free(alt_sorted);

        for (order, 0..) |src, dst| {
            pos_sorted[dst] = static_positions[src];
            idx_sorted[dst] = static_atom_indices[src];
            rad_sorted[dst] = static_radii[src];
            flg_sorted[dst] = static_flags[src];
            alt_sorted[dst] = static_altlocs[src];
            order[dst] = @intCast(dst);
        }
        @memcpy(static_positions, pos_sorted);
        @memcpy(static_atom_indices, idx_sorted);
        @memcpy(static_radii, rad_sorted);
        @memcpy(static_flags, flg_sorted);
        @memcpy(static_altlocs, alt_sorted);
        allocator.free(pos_sorted);
        allocator.free(idx_sorted);
        allocator.free(rad_sorted);
        allocator.free(flg_sorted);
        allocator.free(alt_sorted);
    }

    // Compute centroid (mean position) and bounding radius for each mover.
    // Centroid is averaged over all orientation positions; bounding radius is the
    // max distance from the centroid to any orientation position.
    // Used by scoreMover for early-exit of distant mover-vs-mover pairs:
    //   skip if dist(centroid_a, centroid_b) > search_radius + radius_a + radius_b
    const mover_centroids = try allocator.alloc(math_mod.Vec3(f32), movers.len);
    errdefer allocator.free(mover_centroids);
    const mover_radii = try allocator.alloc(f32, movers.len);
    errdefer allocator.free(mover_radii);

    for (movers, 0..) |m, mi| {
        var sum = math_mod.Vec3(f32).zero;
        var count: usize = 0;
        for (m.orientations) |orient| {
            for (orient.positions) |pos| {
                if (mover_mod.isAbsentPos(pos)) continue;
                sum = sum.add(pos);
                count += 1;
            }
        }
        const centroid = if (count > 0) sum.scale(1.0 / @as(f32, @floatFromInt(count))) else math_mod.Vec3(f32).zero;
        mover_centroids[mi] = centroid;

        var max_r2: f32 = 0.0;
        for (m.orientations) |orient| {
            for (orient.positions) |pos| {
                if (mover_mod.isAbsentPos(pos)) continue;
                const d = pos.sub(centroid);
                const r2 = d.dot(d);
                if (r2 > max_r2) max_r2 = r2;
            }
        }
        mover_radii[mi] = @sqrt(max_r2);
    }

    const neighbors = try buildMoverNeighbors(allocator, mover_centroids, mover_radii);
    errdefer allocator.free(neighbors.offsets);
    errdefer allocator.free(neighbors.list);
    const exclusions = try exclusion_mod.build(allocator, movers, atoms);

    return .{
        .exclusions = exclusions,
        .mover_neighbor_offsets = neighbors.offsets,
        .mover_neighbors = neighbors.list,
        .cell_list = cell_list,
        .static_positions = static_positions,
        .static_atom_indices = static_atom_indices,
        .static_radii = static_radii,
        .static_flags = static_flags,
        .static_altlocs = static_altlocs,
        .max_static_radius = max_static_radius,
        .mover_centroids = mover_centroids,
        .mover_radii = mover_radii,
        .mover_atom_radii = mover_atom_radii,
        .mover_atom_altlocs = mover_atom_altlocs,
    };
}

/// Search radius around each mover atom used by mover scoring, in Angstrom.
/// Covers large ions (e.g. Car 1.75 + Cs 3.01 + 0.50 = 5.26 A).
const score_search_radius: f32 = 5.5;

/// Movers whose bounding radius is above this are paired against every mover
/// instead of through the sweep. Absent H positions are left out of the radius,
/// so this only guards unusual movers.
const sweep_radius_limit: f32 = 10.0;

fn mayInteract(centroids: []const math_mod.Vec3(f32), radii: []const f32, a: usize, b: usize) bool {
    const cutoff = score_search_radius + radii[a] + radii[b];
    const d = centroids[a].sub(centroids[b]);
    return d.dot(d) <= cutoff * cutoff;
}

/// Build the neighbor lists of `ScoreContext.mover_neighbors`. Pairs of
/// ordinary movers are found with a sweep along x; movers with a large
/// bounding radius are tested against all others. Every candidate pair goes
/// through the same test as the scoring loop used before, so the lists hold
/// exactly the movers that loop would have scored.
fn buildMoverNeighbors(
    allocator: Allocator,
    centroids: []const math_mod.Vec3(f32),
    radii: []const f32,
) !struct { offsets: []u32, list: []u32 } {
    const n = centroids.len;
    var edges = std.ArrayListUnmanaged([2]u32).empty;
    defer edges.deinit(allocator);

    const order = try allocator.alloc(u32, n);
    defer allocator.free(order);
    var n_small: usize = 0;
    for (0..n) |i| {
        if (radii[i] <= sweep_radius_limit) {
            order[n_small] = @intCast(i);
            n_small += 1;
        }
    }
    const small = order[0..n_small];
    std.mem.sort(u32, small, centroids, struct {
        fn lessThan(c: []const math_mod.Vec3(f32), a: u32, b: u32) bool {
            return c[a].x < c[b].x;
        }
    }.lessThan);
    const window = score_search_radius + 2 * sweep_radius_limit;
    for (small, 0..) |a, k| {
        for (small[k + 1 ..]) |b| {
            if (centroids[b].x - centroids[a].x > window) break;
            if (mayInteract(centroids, radii, a, b)) try edges.append(allocator, .{ a, b });
        }
    }
    for (0..n) |a| {
        if (radii[a] <= sweep_radius_limit) continue;
        for (0..n) |b| {
            if (b == a) continue;
            // A pair of two large movers is visited twice; keep it once.
            if (radii[b] > sweep_radius_limit and b < a) continue;
            if (mayInteract(centroids, radii, a, b)) try edges.append(allocator, .{ @intCast(a), @intCast(b) });
        }
    }

    const offsets = try allocator.alloc(u32, n + 1);
    errdefer allocator.free(offsets);
    @memset(offsets, 0);
    for (edges.items) |e| {
        offsets[e[0] + 1] += 1;
        offsets[e[1] + 1] += 1;
    }
    for (0..n) |i| offsets[i + 1] += offsets[i];
    const list = try allocator.alloc(u32, offsets[n]);
    errdefer allocator.free(list);
    const fill = try allocator.alloc(u32, n);
    defer allocator.free(fill);
    @memcpy(fill, offsets[0..n]);
    for (edges.items) |e| {
        list[fill[e[0]]] = e[1];
        fill[e[0]] += 1;
        list[fill[e[1]]] = e[0];
        fill[e[1]] += 1;
    }
    for (0..n) |i| std.mem.sort(u32, list[offsets[i]..offsets[i + 1]], {}, std.sort.asc(u32));
    return .{ .offsets = offsets, .list = list };
}

/// Check whether a given atom index belongs to a specific mover.
pub fn isMoverAtom(m: *const Mover, atom_idx: u32) bool {
    for (m.atom_indices) |ai| {
        if (ai == atom_idx) return true;
    }
    return false;
}

/// Atom pairs score zero once their gap exceeds this, in Angstrom: twice the
/// default probe radius, the farthest a dot's probe can reach. The interaction
/// graph uses it to decide which movers can affect each other.
pub const contact_margin: f32 = 0.5;

/// Score atom `a` against atom `other`: the dot score of `a`'s surface against
/// `other` (`scorer.pairDotScore`). Positive for contacts and H-bonds,
/// negative for bumps. Not symmetric: the dots are on `a`.
pub fn scorePair(a: Atom, other: Atom, scoring_params: scorer_mod.ScoringParams, gap_scale: f32) f32 {
    return scorePairSoA(a.pos, a.vdw_radius, a.flags, other.pos, other.vdw_radius, other.flags, scoring_params, gap_scale);
}

/// Like scorePair but takes individual fields instead of Atom structs.
/// Used in the static-atom scoring path to read from compact SoA arrays,
/// reducing cache pressure compared to loading full Atom structs (~64B each).
pub fn scorePairSoA(
    pos_a: math_mod.Vec3(f32),
    radius_a: f32,
    flags_a: element.AtomFlags,
    pos_b: math_mod.Vec3(f32),
    radius_b: f32,
    flags_b: element.AtomFlags,
    scoring_params: scorer_mod.ScoringParams,
    gap_scale: f32,
) f32 {
    const diff = pos_a.sub(pos_b);
    const dist2 = diff.dot(diff);
    const reach = radius_a + radius_b + 2.0 * scoring_params.probe_radius;
    if (dist2 >= reach * reach) return 0.0;
    var params = scoring_params;
    params.gap_scale = gap_scale;
    const hb_cut = scorer_mod.hbCutoff(flags_a, flags_b, params);
    return scorer_mod.pairDotScore(@sqrt(dist2), radius_a, radius_b, hb_cut, flags_b.hb_only_dummy, params);
}

/// Score a mover against the model using explicit positions for its atoms.
///
/// `positions_override` provides the positions for the mover's atoms in the same
/// order as `m.atom_indices`. This avoids writing to `model.atoms` during scoring,
/// which is required for thread-safe parallel optimization: concurrent threads can
/// each call this function with different orientation positions without data races.
///
/// Other movers' atoms are read from `model.atoms` at their current positions
/// (which is their initial or last-applied coarse orientation — acceptable for the
/// parallel coarse/fine search phases).
///
/// Static (non-mover) atoms are queried via CellList spatial index (O(nearby)).
/// Mover-controlled atoms are scored by direct iteration.
pub fn scoreMoverWithPositions(
    m: *const Mover,
    mover_idx: u32,
    positions_override: []const math_mod.Vec3(f32),
    flags_override: ?[]const element.AtomFlags,
    movers: []const Mover,
    model: *const Model,
    scoring_params: scorer_mod.ScoringParams,
    gap_scale: f32,
    score_ctx: *const ScoreContext,
    allocator: Allocator,
    scratch: *std.ArrayListUnmanaged(u32),
) f32 {
    return scoreMoverExcluding(m, mover_idx, positions_override, flags_override, movers, model, scoring_params, gap_scale, score_ctx, allocator, scratch, null);
}

/// Like `scoreMoverWithPositions`, but skips every other mover whose entry in
/// `skip_movers` is true. Brute-force search uses it for the part of a mover's
/// score that does not depend on the other movers of its clique.
pub fn scoreMoverExcluding(
    m: *const Mover,
    mover_idx: u32,
    positions_override: []const math_mod.Vec3(f32),
    flags_override: ?[]const element.AtomFlags,
    movers: []const Mover,
    model: *const Model,
    scoring_params: scorer_mod.ScoringParams,
    gap_scale: f32,
    score_ctx: *const ScoreContext,
    allocator: Allocator,
    scratch: *std.ArrayListUnmanaged(u32),
    skip_movers: ?[]const bool,
) f32 {
    var total: f32 = 0;
    const atoms = model.atoms.items;
    const margin = 2.0 * scoring_params.probe_radius;
    var pair_params = scoring_params;
    pair_params.gap_scale = gap_scale;
    _ = allocator;
    _ = scratch;

    for (m.atom_indices, 0..) |ai, j| {
        if (ai == Mover.ABSENT_IDX) continue;
        // Use the override position (and flags when provided) for this mover's atom.
        const a_pos = positions_override[j];
        if (mover_mod.isAbsentPos(a_pos)) continue;
        const a_radius = score_ctx.mover_atom_radii[ai];
        const a_altloc = score_ctx.mover_atom_altlocs[ai];
        const a_flags = if (flags_override) |fo| fo[j] else atoms[ai].flags;
        const excl = score_ctx.exclusions.of(ai);

        // Static atoms: direct cell-contiguous scan with single distance computation
        // and tight per-atom query radius (avoids scratch buffer and double distance eval).
        if (score_ctx.cell_list) |cl| {
            if (cl.nx > 0 and std.math.isFinite(a_pos.x) and std.math.isFinite(a_pos.y) and std.math.isFinite(a_pos.z)) {
                const eff_r = @min(score_search_radius, a_radius + score_ctx.max_static_radius + margin);
                const cell_steps: i64 = @intFromFloat(@ceil(eff_r / cl.cell_size));
                const qx_f = @floor((@as(f64, a_pos.x) - @as(f64, cl.x_min)) / @as(f64, cl.cell_size));
                const qy_f = @floor((@as(f64, a_pos.y) - @as(f64, cl.y_min)) / @as(f64, cl.cell_size));
                const qz_f = @floor((@as(f64, a_pos.z) - @as(f64, cl.z_min)) / @as(f64, cl.cell_size));
                if (@abs(qx_f) <= 1.0e15 and @abs(qy_f) <= 1.0e15 and @abs(qz_f) <= 1.0e15) {
                    const qcx: i64 = @intFromFloat(qx_f);
                    const qcy: i64 = @intFromFloat(qy_f);
                    const qcz: i64 = @intFromFloat(qz_f);
                    const x0: i64 = @max(0, qcx - cell_steps);
                    const x1: i64 = @min(@as(i64, @intCast(cl.nx)) - 1, qcx + cell_steps);
                    const y0: i64 = @max(0, qcy - cell_steps);
                    const y1: i64 = @min(@as(i64, @intCast(cl.ny)) - 1, qcy + cell_steps);
                    const z0: i64 = @max(0, qcz - cell_steps);
                    const z1: i64 = @min(@as(i64, @intCast(cl.nz)) - 1, qcz + cell_steps);
                    if (x0 <= x1 and y0 <= y1 and z0 <= z1) {
                        const stride_y: usize = @intCast(cl.nx);
                        const stride_z: usize = stride_y * @as(usize, cl.ny);
                        const x0_u: usize = @intCast(x0);
                        const x1_u: usize = @intCast(x1);
                        const s_pos = score_ctx.static_positions;
                        const s_idx = score_ctx.static_atom_indices;
                        const s_rad = score_ctx.static_radii;
                        const s_flg = score_ctx.static_flags;
                        const s_alt = score_ctx.static_altlocs;

                        var cz = z0;
                        while (cz <= z1) : (cz += 1) {
                            const cz_off = @as(usize, @intCast(cz)) * stride_z;
                            var cy = y0;
                            while (cy <= y1) : (cy += 1) {
                                const row_off = cz_off + @as(usize, @intCast(cy)) * stride_y;
                                const start = cl.cell_offsets[row_off + x0_u];
                                const end = cl.cell_offsets[row_off + x1_u + 1];
                                for (start..end) |si| {
                                    const diff = a_pos.sub(s_pos[si]);
                                    const dist2 = diff.dot(diff);
                                    const rb = s_rad[si];
                                    const reach = a_radius + rb + margin;
                                    if (dist2 >= reach * reach) continue;
                                    if (!mover_mod.altlocCompatible(a_altloc, s_alt[si])) continue;
                                    if (sliceContainsSorted(excl, s_idx[si])) continue;
                                    const fb = s_flg[si];
                                    const hb_cut = scorer_mod.hbCutoff(a_flags, fb, pair_params);
                                    total += scorer_mod.pairDotScore(@sqrt(dist2), a_radius, rb, hb_cut, fb.hb_only_dummy, pair_params);
                                }
                            }
                        }
                    }
                }
            }
        } else {
            // Fallback: pairwise scan of all static atoms (no CellList available).
            for (0..score_ctx.static_atom_indices.len) |static_idx| {
                const diff = a_pos.sub(score_ctx.static_positions[static_idx]);
                const dist2 = diff.dot(diff);
                const rb = score_ctx.static_radii[static_idx];
                const reach = a_radius + rb + margin;
                if (dist2 >= reach * reach) continue;
                if (!mover_mod.altlocCompatible(a_altloc, score_ctx.static_altlocs[static_idx])) continue;
                if (sliceContainsSorted(excl, score_ctx.static_atom_indices[static_idx])) continue;
                const fb = score_ctx.static_flags[static_idx];
                const hb_cut = scorer_mod.hbCutoff(a_flags, fb, pair_params);
                total += scorer_mod.pairDotScore(@sqrt(dist2), a_radius, rb, hb_cut, fb.hb_only_dummy, pair_params);
            }
        }

        // Mover-controlled atoms: score directly with current coordinates.
        for (score_ctx.neighborsOf(mover_idx)) |other_idx| {
            if (skip_movers) |skip| if (skip[other_idx]) continue;
            for (movers[other_idx].atom_indices) |oi| {
                if (oi == Mover.ABSENT_IDX or oi == ai) continue;
                if (mover_mod.isAbsentPos(atoms[oi].pos)) continue;
                const diff = a_pos.sub(atoms[oi].pos);
                const dist2 = diff.dot(diff);
                const rb = score_ctx.mover_atom_radii[oi];
                const reach = a_radius + rb + margin;
                if (dist2 >= reach * reach) continue;
                if (!mover_mod.altlocCompatible(a_altloc, score_ctx.mover_atom_altlocs[oi])) continue;
                if (sliceContainsSorted(excl, oi)) continue;
                const fb = atoms[oi].flags;
                const hb_cut = scorer_mod.hbCutoff(a_flags, fb, pair_params);
                total += scorer_mod.pairDotScore(@sqrt(dist2), a_radius, rb, hb_cut, fb.hb_only_dummy, pair_params);
            }
        }
    }
    return total;
}

inline fn sliceContainsSorted(sorted: []const u32, target: u32) bool {
    // Exclusion lists are small (typically 3-15 entries); linear scan with early
    // exit is branch-friendlier than binary search in the hot inner loop.
    for (sorted) |v| {
        if (v == target) return true;
        if (v > target) return false;
    }
    return false;
}

/// Whether two movers can interact at all, using the same centroid early-exit
/// test as `scoreMoverExcluding`.
pub fn moversMayInteract(score_ctx: *const ScoreContext, a: u32, b: u32) bool {
    return mayInteract(score_ctx.mover_centroids, score_ctx.mover_radii, a, b);
}

/// Score mover `a`'s atoms in orientation `oa` against mover `b`'s atoms in
/// orientation `ob` without mutating `atoms`. Safe for parallel clique table builds.
pub fn scoreMoverPairOrientations(
    a: *const Mover,
    oa: u16,
    b: *const Mover,
    ob: u16,
    atoms: []const Atom,
    scoring_params: scorer_mod.ScoringParams,
    gap_scale: f32,
    score_ctx: *const ScoreContext,
) f32 {
    var total: f32 = 0;
    const orient_a = a.orientations[oa];
    const orient_b = b.orientations[ob];
    for (a.atom_indices, 0..) |ai, ja| {
        if (ai == Mover.ABSENT_IDX) continue;
        const a_pos = orient_a.positions[ja];
        if (mover_mod.isAbsentPos(a_pos)) continue;
        const a_radius = score_ctx.mover_atom_radii[ai];
        const a_altloc = score_ctx.mover_atom_altlocs[ai];
        const a_flags = if (orient_a.flags) |fo| fo[ja] else atoms[ai].flags;
        for (b.atom_indices, 0..) |oi, jb| {
            if (oi == Mover.ABSENT_IDX or oi == ai) continue;
            if (!mover_mod.altlocCompatible(a_altloc, score_ctx.mover_atom_altlocs[oi])) continue;
            const b_pos = orient_b.positions[jb];
            if (mover_mod.isAbsentPos(b_pos)) continue;
            if (score_ctx.exclusions.excludes(ai, oi)) continue;
            const b_flags = if (orient_b.flags) |fo| fo[jb] else atoms[oi].flags;
            total += scorePairSoA(
                a_pos,
                a_radius,
                a_flags,
                b_pos,
                score_ctx.mover_atom_radii[oi],
                b_flags,
                scoring_params,
                gap_scale,
            );
        }
    }
    return total;
}

/// Score mover `a`'s atoms against mover `b`'s atoms at their current
/// positions and flags in `atoms`. This is the term that `scoreMoverExcluding`
/// adds for `b` when scoring `a`; it is not symmetric, because H-bond
/// detection reads the flags of the scored atom first.
pub fn scoreMoverPair(
    a: *const Mover,
    b: *const Mover,
    atoms: []const Atom,
    scoring_params: scorer_mod.ScoringParams,
    gap_scale: f32,
    score_ctx: *const ScoreContext,
) f32 {
    var total: f32 = 0;
    for (a.atom_indices) |ai| {
        if (ai == Mover.ABSENT_IDX) continue;
        const a_pos = atoms[ai].pos;
        if (mover_mod.isAbsentPos(a_pos)) continue;
        const a_radius = score_ctx.mover_atom_radii[ai];
        const a_altloc = score_ctx.mover_atom_altlocs[ai];
        const a_flags = atoms[ai].flags;
        for (b.atom_indices) |oi| {
            if (oi == Mover.ABSENT_IDX or oi == ai) continue;
            if (!mover_mod.altlocCompatible(a_altloc, score_ctx.mover_atom_altlocs[oi])) continue;
            if (mover_mod.isAbsentPos(atoms[oi].pos)) continue;
            if (score_ctx.exclusions.excludes(ai, oi)) continue;
            total += scorePairSoA(
                a_pos,
                a_radius,
                a_flags,
                atoms[oi].pos,
                score_ctx.mover_atom_radii[oi],
                atoms[oi].flags,
                scoring_params,
                gap_scale,
            );
        }
    }
    return total;
}

/// Score a mover's current orientation against the model.
/// Reads atom positions from model.atoms — only safe to call sequentially
/// (e.g. brute-force and greedy clique search where orientations are applied first).
/// For parallel singleton/fine-search use scoreMoverWithPositions instead.
pub fn scoreMover(
    m: *const Mover,
    mover_idx: u32,
    movers: []const Mover,
    model: *const Model,
    scoring_params: scorer_mod.ScoringParams,
    gap_scale: f32,
    score_ctx: *const ScoreContext,
    allocator: Allocator,
    scratch: *std.ArrayListUnmanaged(u32),
) f32 {
    return scoreMoverWithPositions(
        m,
        mover_idx,
        blk: {
            var pos_buf: [64]math_mod.Vec3(f32) = undefined;
            const n = m.atom_indices.len;
            if (n > pos_buf.len) {
                std.log.err("mover has {d} atoms, exceeding stack buffer of {d}", .{ n, pos_buf.len });
                return -std.math.inf(f32);
            }
            for (m.atom_indices, 0..) |ai, i| {
                pos_buf[i] = if (ai == Mover.ABSENT_IDX) Mover.ABSENT_H_POS else model.atoms.items[ai].pos;
            }
            break :blk pos_buf[0..n];
        },
        null,
        movers,
        model,
        scoring_params,
        gap_scale,
        score_ctx,
        allocator,
        scratch,
    );
}

// ── Tests ─────────────────────────────────────────────────────────────────────

const testing = std.testing;

test "scorePair returns correct values for all branches" {
    const params = scorer_mod.ScoringParams{};
    const gap_scale = params.gap_scale;
    const origin = math_mod.Vec3(f32){ .x = 0, .y = 0, .z = 0 };

    // Out of reach (gap beyond the contact margin): zero.
    {
        const a = Atom{ .pos = origin, .vdw_radius = 1.7 };
        const b = Atom{ .pos = .{ .x = 10, .y = 0, .z = 0 }, .vdw_radius = 1.7 };
        try testing.expectEqual(@as(f32, 0.0), scorePair(a, b, params, gap_scale));
    }
    // Small gap: contact, positive.
    {
        const a = Atom{ .pos = origin, .vdw_radius = 1.7 };
        const b = Atom{ .pos = .{ .x = 3.6, .y = 0, .z = 0 }, .vdw_radius = 1.7 };
        try testing.expect(scorePair(a, b, params, gap_scale) > 0.0);
    }
    // Overlap without H-bond flags: bump, negative.
    {
        const a = Atom{ .pos = origin, .vdw_radius = 1.7 };
        const b = Atom{ .pos = .{ .x = 3.0, .y = 0, .z = 0 }, .vdw_radius = 1.7 };
        try testing.expect(scorePair(a, b, params, gap_scale) < 0.0);
    }
    // Same overlap between donor and acceptor: H-bond, positive.
    {
        const a = Atom{ .pos = origin, .vdw_radius = 1.7, .flags = .{ .donor = true } };
        const b = Atom{ .pos = .{ .x = 3.0, .y = 0, .z = 0 }, .vdw_radius = 1.7, .flags = .{ .acceptor = true } };
        try testing.expect(scorePair(a, b, params, gap_scale) > 0.0);
    }
    // Values are the analytic dot score.
    {
        const a = Atom{ .pos = origin, .vdw_radius = 1.05, .flags = .{ .donor = true } };
        const b = Atom{ .pos = .{ .x = 1.9, .y = 0, .z = 0 }, .vdw_radius = 1.4, .flags = .{ .acceptor = true } };
        const expected = scorer_mod.pairDotScore(1.9, 1.05, 1.4, params.min_reg_hb_gap, false, params);
        try testing.expectApproxEqAbs(expected, scorePair(a, b, params, gap_scale), 1e-5);
    }
}

test "scorePairSoA produces identical results to scorePair" {
    const params = scorer_mod.ScoringParams{};
    const gap_scale = params.gap_scale;

    // Test all 4 branches with the same atom configurations
    const TestCase = struct {
        pos_a: math_mod.Vec3(f32),
        r_a: f32,
        flags_a: element.AtomFlags,
        pos_b: math_mod.Vec3(f32),
        r_b: f32,
        flags_b: element.AtomFlags,
    };
    const test_cases = [_]TestCase{
        // Branch 1: No interaction (far apart)
        .{ .pos_a = .{ .x = 0, .y = 0, .z = 0 }, .r_a = 1.7, .flags_a = .{}, .pos_b = .{ .x = 10, .y = 0, .z = 0 }, .r_b = 1.7, .flags_b = .{} },
        // Branch 2: Contact (within threshold, sum_r=3.4, threshold=3.9)
        .{ .pos_a = .{ .x = 0, .y = 0, .z = 0 }, .r_a = 1.7, .flags_a = .{}, .pos_b = .{ .x = 3.6, .y = 0, .z = 0 }, .r_b = 1.7, .flags_b = .{} },
        // Branch 3: Bump (overlap, no H-bond)
        .{ .pos_a = .{ .x = 0, .y = 0, .z = 0 }, .r_a = 1.7, .flags_a = .{}, .pos_b = .{ .x = 3.0, .y = 0, .z = 0 }, .r_b = 1.7, .flags_b = .{} },
        // Branch 4: H-bond (overlap with donor + acceptor)
        .{ .pos_a = .{ .x = 0, .y = 0, .z = 0 }, .r_a = 1.7, .flags_a = .{ .donor = true }, .pos_b = .{ .x = 3.0, .y = 0, .z = 0 }, .r_b = 1.7, .flags_b = .{ .acceptor = true } },
    };

    for (test_cases) |tc| {
        const atom_a = Atom{ .pos = tc.pos_a, .vdw_radius = tc.r_a, .flags = tc.flags_a };
        const atom_b = Atom{ .pos = tc.pos_b, .vdw_radius = tc.r_b, .flags = tc.flags_b };
        const score_pair_result = scorePair(atom_a, atom_b, params, gap_scale);
        const score_soa = scorePairSoA(tc.pos_a, tc.r_a, tc.flags_a, tc.pos_b, tc.r_b, tc.flags_b, params, gap_scale);
        try testing.expectEqual(score_pair_result, score_soa);
    }
}

test "buildMoverNeighbors matches the all-pairs centroid test" {
    const allocator = testing.allocator;
    var prng = std.Random.DefaultPrng.init(42);
    const rand = prng.random();
    const n = 300;
    var centroids: [n]math_mod.Vec3(f32) = undefined;
    var radii: [n]f32 = undefined;
    for (0..n) |i| {
        centroids[i] = .{ .x = rand.float(f32) * 80, .y = rand.float(f32) * 40, .z = rand.float(f32) * 40 };
        // A few movers with an absent H far away get a very large radius.
        radii[i] = if (i % 37 == 0) 900 + rand.float(f32) * 100 else rand.float(f32) * 4;
    }
    const nb = try buildMoverNeighbors(allocator, &centroids, &radii);
    defer allocator.free(nb.offsets);
    defer allocator.free(nb.list);

    var expected = std.ArrayListUnmanaged(u32).empty;
    defer expected.deinit(allocator);
    for (0..n) |a| {
        expected.clearRetainingCapacity();
        for (0..n) |b| {
            if (b != a and mayInteract(&centroids, &radii, a, b)) try expected.append(allocator, @intCast(b));
        }
        try testing.expectEqualSlices(u32, expected.items, nb.list[nb.offsets[a]..nb.offsets[a + 1]]);
    }
}
