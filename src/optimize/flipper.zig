//! Flip movers for Asn/Gln (amide flip) and His (histidine ring flip).

const std = @import("std");
const math_mod = @import("../math.zig");
const model_mod = @import("../model.zig");
const mover_mod = @import("mover.zig");

const Vec3 = math_mod.Vec3;
const Atom = model_mod.Atom;
const Mover = mover_mod.Mover;
const Orientation = mover_mod.Orientation;
const element = @import("../element.zig");
const AtomFlags = element.AtomFlags;
const bond_policy = @import("../place/bond_policy.zig");
const geometry = @import("../place/geometry.zig");

/// Compute planar NH2 hydrogen positions given:
///   n_pos: the nitrogen position
///   c_pos: the carbon bonded to N (e.g. CG or CD)
///   o_pos: the oxygen bonded to C (for reference plane)
/// Returns [2]Vec3(f32): the two H positions on the amide nitrogen.
fn computeAmideNH2(n_pos: Vec3(f32), c_pos: Vec3(f32), o_pos: Vec3(f32), mode: bond_policy.BondLengthMode) [2]Vec3(f32) {
    const bond_len = bond_policy.adjustedBondLength(mode, 1.00, .N, .Hpol);
    const half_angle_deg: f32 = 60.0; // half of 120°

    // Vector from C to N
    const cn = n_pos.sub(c_pos).normalize();
    // Vector from C to O (to define the plane)
    const co = o_pos.sub(c_pos).normalize();

    // Normal to the C-N-O plane
    const normal = cn.cross(co).normalize();

    // The two H atoms are placed symmetrically around the C-N direction
    // in the plane of the amide group, at bond_len from N.
    // We rotate cn by +half_angle and -half_angle around the normal.
    const h1_dir = math_mod.rotateAroundAxis(f32, n_pos.add(cn.scale(bond_len)), n_pos, normal, half_angle_deg);
    const h2_dir = math_mod.rotateAroundAxis(f32, n_pos.add(cn.scale(bond_len)), n_pos, normal, -half_angle_deg);

    return .{ h1_dir, h2_dir };
}

/// Create an amide flip mover for Asn or Gln.
/// o_idx: index of the O atom (OD1 or OE1)
/// n_idx: index of the N atom (ND2 or NE2)
/// h1_idx, h2_idx: indices of the two H atoms on N
/// c_idx: index of the C atom (CG or CD) for H recalculation
pub fn createAmideFlipper(
    allocator: std.mem.Allocator,
    atoms: []const Atom,
    o_idx: u32,
    n_idx: u32,
    h1_idx: u32,
    h2_idx: u32,
    c_idx: u32,
    residue_idx: u32,
    mode: bond_policy.BondLengthMode,
) !Mover {
    const n_orientations = 2;
    const n_atoms_per = 4;

    const o_pos = atoms[o_idx].pos;
    const n_pos = atoms[n_idx].pos;
    const h1_pos = atoms[h1_idx].pos;
    const h2_pos = atoms[h2_idx].pos;
    const c_pos = atoms[c_idx].pos;

    // Orientation 1: swapped O<->N, recompute H positions
    // After swap: new N is at old O position, new O is at old N position
    const new_n_pos = o_pos; // N moves to where O was
    const new_o_pos = n_pos; // O moves to where N was
    const new_hs = computeAmideNH2(new_n_pos, c_pos, new_o_pos, mode);

    // Allocate one contiguous block for all orientation positions.
    const all_positions = try allocator.alloc(Vec3(f32), n_orientations * n_atoms_per);
    errdefer allocator.free(all_positions);

    const orientations = try allocator.alloc(Orientation, n_orientations);
    errdefer allocator.free(orientations);

    // Orientation 0: original positions (O, N, H1, H2)
    const pos0 = all_positions[0..n_atoms_per];
    pos0[0] = o_pos;
    pos0[1] = n_pos;
    pos0[2] = h1_pos;
    pos0[3] = h2_pos;
    orientations[0] = .{ .positions = pos0, .penalty = 0.0 };

    // Orientation 1: swapped positions
    const pos1 = all_positions[n_atoms_per .. 2 * n_atoms_per];
    pos1[0] = new_o_pos;
    pos1[1] = new_n_pos;
    pos1[2] = new_hs[0];
    pos1[3] = new_hs[1];
    orientations[1] = .{ .positions = pos1, .penalty = 0.5 };

    const atom_indices = try allocator.alloc(u32, 4);
    errdefer allocator.free(atom_indices);
    atom_indices[0] = o_idx;
    atom_indices[1] = n_idx;
    atom_indices[2] = h1_idx;
    atom_indices[3] = h2_idx;

    return Mover{
        .kind = .amide_flip,
        .residue_idx = residue_idx,
        .atom_indices = atom_indices,
        .orientations = orientations,
        .allocator = allocator,
        .positions_backing = all_positions,
    };
}

const ABSENT_H_POS = Mover.ABSENT_H_POS;

/// Compute position of a ring H (HD1 on ND1 or HE2 on NE2) given:
///   n_pos: the nitrogen bearing the H
///   bonded1, bonded2: the two atoms bonded to N in the ring
fn computeRingNH(n_pos: Vec3(f32), bonded1: Vec3(f32), bonded2: Vec3(f32), mode: bond_policy.BondLengthMode) Vec3(f32) {
    const bond_len = bond_policy.adjustedBondLength(mode, 1.02, .N, .Hpol);
    // Place H in the plane opposite to the bisector of the two ring bonds
    const v1 = bonded1.sub(n_pos).normalize();
    const v2 = bonded2.sub(n_pos).normalize();
    const bisector = v1.add(v2).normalize();
    return n_pos.add(bisector.scale(-bond_len));
}

/// Compute position of a ring aromatic C-H (HD2 on CD2 or HE1 on CE1) given:
///   c_pos: the ring carbon bearing the H
///   bonded1, bonded2: the two atoms bonded to C in the ring
fn computeRingCH(c_pos: Vec3(f32), bonded1: Vec3(f32), bonded2: Vec3(f32), mode: bond_policy.BondLengthMode) Vec3(f32) {
    const bond_len = bond_policy.adjustedBondLength(mode, 1.08, .C, .Har);
    const v1 = bonded1.sub(c_pos).normalize();
    const v2 = bonded2.sub(c_pos).normalize();
    const bisector = v1.add(v2).normalize();
    return c_pos.add(bisector.scale(-bond_len));
}

/// Create a His flip mover.
/// Neutral His (`!charged`, `allow_flip`): 4 orientations (2 flip states × HIE/HID).
/// Neutral His with `allow_flip == false` (`--no-flip`): 2 orientations (unflipped HIE/HID).
/// `charged` (HIP, from a pKa-derived state, `allow_flip == true`): 2 orientations (2 flip states, both H).
///
/// Atom order in atom_indices / positions: [ND1, CD2, CE1, NE2, HD1, HE2, HD2, HE1]
/// Optional H indices (hd1_idx, he2_idx, hd2_idx, he1_idx) use `Mover.ABSENT_IDX` when null.
pub fn createHisFlipper(
    allocator: std.mem.Allocator,
    atoms: []const Atom,
    nd1_idx: u32,
    cd2_idx: u32,
    ce1_idx: u32,
    ne2_idx: u32,
    cg_idx: ?u32,
    hd1_idx: ?u32,
    he2_idx: ?u32,
    hd2_idx: ?u32,
    he1_idx: ?u32,
    residue_idx: u32,
    mode: bond_policy.BondLengthMode,
    charged: bool,
    allow_flip: bool,
) !Mover {
    const n_orientations: usize = if (charged or !allow_flip) 2 else 4;
    const n_atoms_per = 8;

    // --- Original ring positions ---
    const nd1 = atoms[nd1_idx].pos;
    const cd2 = atoms[cd2_idx].pos;
    const ce1 = atoms[ce1_idx].pos;
    const ne2 = atoms[ne2_idx].pos;
    const cg = if (cg_idx) |idx| atoms[idx].pos else null;

    // Original H positions (if atoms exist)
    const hd1_orig: Vec3(f32) = if (hd1_idx) |idx| atoms[idx].pos else ABSENT_H_POS;
    const he2_orig: Vec3(f32) = if (he2_idx) |idx| atoms[idx].pos else ABSENT_H_POS;
    const hd2_orig: Vec3(f32) = if (hd2_idx) |idx| atoms[idx].pos else ABSENT_H_POS;
    const he1_orig: Vec3(f32) = if (he1_idx) |idx| atoms[idx].pos else ABSENT_H_POS;

    // Compute H positions based on true bonded ring neighbors:
    //   ND1 is bonded to CE1 and CG (fall back to CD2 only if CG is absent)
    //   NE2 is bonded to CE1 and CD2
    //   CD2 is bonded to CG and NE2
    //   CE1 is bonded to ND1 and NE2
    const hd1_computed = computeRingNH(nd1, ce1, cg orelse cd2, mode);
    const he2_computed = computeRingNH(ne2, ce1, cd2, mode);

    // --- Flipped ring positions ---
    // Swap ND1<->CD2 and CE1<->NE2
    const nd1_f = cd2; // ND1 goes to CD2 position
    const cd2_f = nd1; // CD2 goes to ND1 position
    const ce1_f = ne2; // CE1 goes to NE2 position
    const ne2_f = ce1; // NE2 goes to CE1 position

    // Flipped H positions: ND1_f is bonded to CE1_f and CG; CD2_f is bonded to CG and NE2_f
    const hd1_f_computed = computeRingNH(nd1_f, ce1_f, cg orelse cd2_f, mode);
    const he2_f_computed = computeRingNH(ne2_f, ce1_f, cd2_f, mode);
    const hd2_f_computed = if (hd2_idx != null) computeRingCH(cd2_f, cg orelse nd1_f, ne2_f, mode) else ABSENT_H_POS;
    const he1_f_computed = if (he1_idx != null) computeRingCH(ce1_f, nd1_f, ne2_f, mode) else ABSENT_H_POS;

    // --- Build orientations ---
    // At neutral pH, HIS is predominantly neutral (HID or HIE, pKa ~6.0).
    // HIP (doubly protonated, +1 charge) is excluded: penalty-based approaches
    // fail because the dot-sphere scoring rewards additional H-bond donors
    // without accounting for desolvation/charge costs, causing nearly all HIS
    // to be assigned HIP regardless of penalty magnitude.
    //
    // Orient 0: no flip, HIE (NE2-HE2 protonated, ND1 acceptor)
    // Orient 1: no flip, HID (ND1-HD1 protonated, NE2 acceptor)
    // Orient 2: flip, HIE
    // Orient 3: flip, HID
    const neutral_penalties = [4]f32{ 0.00, 0.00, 0.50, 0.50 };

    // For each orientation: positions = [ND1, CD2, CE1, NE2, HD1, HE2, HD2, HE1]
    const OrientSpec = struct {
        nd1_p: Vec3(f32),
        cd2_p: Vec3(f32),
        ce1_p: Vec3(f32),
        ne2_p: Vec3(f32),
        hd1_p: Vec3(f32),
        he2_p: Vec3(f32),
        hd2_p: Vec3(f32),
        he1_p: Vec3(f32),
    };

    // Prefer original positions for H if they exist in the original model
    const hd1_no_flip = if (hd1_idx != null) hd1_orig else hd1_computed;
    const he2_no_flip = if (he2_idx != null) he2_orig else he2_computed;

    const neutral_specs = [4]OrientSpec{
        // 0: no flip, HIE (HE2 only)
        .{ .nd1_p = nd1, .cd2_p = cd2, .ce1_p = ce1, .ne2_p = ne2, .hd1_p = ABSENT_H_POS, .he2_p = he2_no_flip, .hd2_p = hd2_orig, .he1_p = he1_orig },
        // 1: no flip, HID (HD1 only)
        .{ .nd1_p = nd1, .cd2_p = cd2, .ce1_p = ce1, .ne2_p = ne2, .hd1_p = hd1_no_flip, .he2_p = ABSENT_H_POS, .hd2_p = hd2_orig, .he1_p = he1_orig },
        // 2: flip, HIE
        .{ .nd1_p = nd1_f, .cd2_p = cd2_f, .ce1_p = ce1_f, .ne2_p = ne2_f, .hd1_p = ABSENT_H_POS, .he2_p = he2_f_computed, .hd2_p = hd2_f_computed, .he1_p = he1_f_computed },
        // 3: flip, HID
        .{ .nd1_p = nd1_f, .cd2_p = cd2_f, .ce1_p = ce1_f, .ne2_p = ne2_f, .hd1_p = hd1_f_computed, .he2_p = ABSENT_H_POS, .hd2_p = hd2_f_computed, .he1_p = he1_f_computed },
    };

    // Flags per orientation: [ND1, CD2, CE1, NE2, HD1, HE2, HD2, HE1]
    // Aromatic ring carbons keep ARA (aromatic+acceptor) in all states.
    // Nitrogens switch donor/acceptor based on protonation.
    // Polar H atoms are donor when present; aromatic C-H (HD2, HE1) are non-polar.
    const ar_acc = AtomFlags{ .aromatic = true, .acceptor = true }; // ring C
    const ar_don = AtomFlags{ .aromatic = true, .donor = true }; // protonated N
    const ar_acc_n = AtomFlags{ .aromatic = true, .acceptor = true }; // unprotonated N
    const h_don = AtomFlags{ .donor = true }; // H atom present
    const h_none = AtomFlags{}; // absent H or non-polar aromatic C-H

    // [ND1, CD2, CE1, NE2, HD1, HE2, HD2, HE1]
    const neutral_flags = [4][n_atoms_per]AtomFlags{
        // 0: HIE (HE2 only) → ND1=acceptor, NE2=donor
        .{ ar_acc_n, ar_acc, ar_acc, ar_don, h_none, h_don, h_none, h_none },
        // 1: HID (HD1 only) → ND1=donor, NE2=acceptor
        .{ ar_don, ar_acc, ar_acc, ar_acc_n, h_don, h_none, h_none, h_none },
        // 2: flip, HIE → ND1=acceptor, NE2=donor (flipped positions)
        .{ ar_acc_n, ar_acc, ar_acc, ar_don, h_none, h_don, h_none, h_none },
        // 3: flip, HID → ND1=donor, NE2=acceptor
        .{ ar_don, ar_acc, ar_acc, ar_acc_n, h_don, h_none, h_none, h_none },
    };

    // HIP: both ring N protonated and positive, both H present.
    const ar_pos = AtomFlags{ .aromatic = true, .donor = true, .positive = true };
    const charged_specs = [2]OrientSpec{
        .{ .nd1_p = nd1, .cd2_p = cd2, .ce1_p = ce1, .ne2_p = ne2, .hd1_p = hd1_no_flip, .he2_p = he2_no_flip, .hd2_p = hd2_orig, .he1_p = he1_orig },
        .{ .nd1_p = nd1_f, .cd2_p = cd2_f, .ce1_p = ce1_f, .ne2_p = ne2_f, .hd1_p = hd1_f_computed, .he2_p = he2_f_computed, .hd2_p = hd2_f_computed, .he1_p = he1_f_computed },
    };
    const charged_flags = [2][n_atoms_per]AtomFlags{
        .{ ar_pos, ar_acc, ar_acc, ar_pos, h_don, h_don, h_none, h_none },
        .{ ar_pos, ar_acc, ar_acc, ar_pos, h_don, h_don, h_none, h_none },
    };
    const charged_penalties = [2]f32{ 0.00, 0.50 };
    const specs: []const OrientSpec = if (charged) &charged_specs else neutral_specs[0..n_orientations];
    const orient_flags: []const [n_atoms_per]AtomFlags = if (charged) &charged_flags else neutral_flags[0..n_orientations];
    const penalties: []const f32 = if (charged) &charged_penalties else neutral_penalties[0..n_orientations];

    // Allocate one contiguous block for all orientation positions.
    const all_positions = try allocator.alloc(Vec3(f32), n_orientations * n_atoms_per);
    errdefer allocator.free(all_positions);

    const orientations = try allocator.alloc(Orientation, n_orientations);
    var allocated: usize = 0;
    errdefer {
        for (orientations[0..allocated]) |o| {
            if (o.flags) |f| allocator.free(f);
        }
        allocator.free(orientations);
    }
    for (specs, 0..) |spec, i| {
        const positions = all_positions[i * n_atoms_per .. (i + 1) * n_atoms_per];
        positions[0] = spec.nd1_p;
        positions[1] = spec.cd2_p;
        positions[2] = spec.ce1_p;
        positions[3] = spec.ne2_p;
        positions[4] = spec.hd1_p;
        positions[5] = spec.he2_p;
        positions[6] = spec.hd2_p;
        positions[7] = spec.he1_p;

        const flags = try allocator.alloc(AtomFlags, n_atoms_per);
        @memcpy(flags, &orient_flags[i]);

        orientations[i] = .{ .positions = positions, .flags = flags, .penalty = penalties[i] };
        allocated += 1;
    }

    // atom_indices: [ND1, CD2, CE1, NE2, HD1, HE2, HD2, HE1]
    const atom_indices = try allocator.alloc(u32, n_atoms_per);
    errdefer allocator.free(atom_indices);
    atom_indices[0] = nd1_idx;
    atom_indices[1] = cd2_idx;
    atom_indices[2] = ce1_idx;
    atom_indices[3] = ne2_idx;
    atom_indices[4] = hd1_idx orelse Mover.ABSENT_IDX;
    atom_indices[5] = he2_idx orelse Mover.ABSENT_IDX;
    atom_indices[6] = hd2_idx orelse Mover.ABSENT_IDX;
    atom_indices[7] = he1_idx orelse Mover.ABSENT_IDX;

    return Mover{
        .kind = .his_flip,
        .residue_idx = residue_idx,
        .atom_indices = atom_indices,
        .orientations = orientations,
        .allocator = allocator,
        .positions_backing = all_positions,
    };
}

/// Create a carboxyl flip mover for a protonated Asp/Glu whose proton's
/// oxygen is left open. 2 orientations: the H syn on the first oxygen, or
/// syn on the second; the unused H sits at the absent sentinel. Anti
/// carboxylic acid conformers are not modelled.
///
/// Atom order in atom_indices / positions: [O1, O2, H1, H2]
pub fn createCarboxylFlipper(
    allocator: std.mem.Allocator,
    atoms: []const Atom,
    o1_idx: u32,
    o2_idx: u32,
    c_idx: u32,
    h1_idx: u32,
    h2_idx: u32,
    residue_idx: u32,
    mode: bond_policy.BondLengthMode,
) !Mover {
    const n_orientations = 2;
    const n_atoms_per = 4;
    const o1 = atoms[o1_idx].pos;
    const o2 = atoms[o2_idx].pos;
    const c = atoms[c_idx].pos;
    const bond_len = bond_policy.adjustedBondLength(mode, 0.97, .O, .Hpol);
    const h1 = geometry.placeH3XR(o1.cast(f64), c.cast(f64), o2.cast(f64), bond_len, 109.5, 0.0).cast(f32);
    const h2 = geometry.placeH3XR(o2.cast(f64), c.cast(f64), o1.cast(f64), bond_len, 109.5, 0.0).cast(f32);

    const o_don = AtomFlags{ .donor = true, .acceptor = true };
    const o_acc = AtomFlags{ .acceptor = true };
    const h_don = AtomFlags{ .donor = true };
    const h_absent = AtomFlags{};
    const specs = [n_orientations][n_atoms_per]Vec3(f32){
        .{ o1, o2, h1, ABSENT_H_POS },
        .{ o1, o2, ABSENT_H_POS, h2 },
    };
    const orient_flags = [n_orientations][n_atoms_per]AtomFlags{
        .{ o_don, o_acc, h_don, h_absent },
        .{ o_acc, o_don, h_absent, h_don },
    };

    const all_positions = try allocator.alloc(Vec3(f32), n_orientations * n_atoms_per);
    errdefer allocator.free(all_positions);
    const orientations = try allocator.alloc(Orientation, n_orientations);
    var allocated: usize = 0;
    errdefer {
        for (orientations[0..allocated]) |o| {
            if (o.flags) |f| allocator.free(f);
        }
        allocator.free(orientations);
    }
    for (specs, orient_flags, 0..) |spec, flag_row, i| {
        const positions = all_positions[i * n_atoms_per .. (i + 1) * n_atoms_per];
        @memcpy(positions, &spec);
        const flags = try allocator.alloc(AtomFlags, n_atoms_per);
        @memcpy(flags, &flag_row);
        orientations[i] = .{ .positions = positions, .flags = flags };
        allocated += 1;
    }

    const atom_indices = try allocator.alloc(u32, n_atoms_per);
    errdefer allocator.free(atom_indices);
    @memcpy(atom_indices, &[n_atoms_per]u32{ o1_idx, o2_idx, h1_idx, h2_idx });

    return Mover{
        .kind = .carboxyl_flip,
        .residue_idx = residue_idx,
        .atom_indices = atom_indices,
        .orientations = orientations,
        .allocator = allocator,
        .positions_backing = all_positions,
    };
}

// ── Tests ─────────────────────────────────────────────────────────────────────

const testing = std.testing;

test "amide flipper has 2 orientations" {
    const allocator = testing.allocator;

    // Simple geometry: C at origin, O along +x, N along +y, H1/H2 near N
    const atoms = [_]Atom{
        .{ .pos = .{ .x = 1.5, .y = 0.0, .z = 0.0 } }, // 0: O (OD1)
        .{ .pos = .{ .x = 0.0, .y = 1.5, .z = 0.0 } }, // 1: N (ND2)
        .{ .pos = .{ .x = 0.2, .y = 2.3, .z = 0.5 } }, // 2: H1
        .{ .pos = .{ .x = -0.2, .y = 2.3, .z = -0.5 } }, // 3: H2
        .{ .pos = .{ .x = 0.0, .y = 0.0, .z = 0.0 } }, // 4: C (CG)
        .{ .pos = .{ .x = -1.0, .y = -1.0, .z = 0.0 } }, // 5: CB
    };

    var mover = try createAmideFlipper(allocator, &atoms, 0, 1, 2, 3, 4, 7, .neutron);
    defer mover.deinit();

    try testing.expectEqual(@as(usize, 2), mover.orientations.len);
    try testing.expectApproxEqAbs(@as(f32, 0.0), mover.orientations[0].penalty, 1e-6);
    try testing.expectApproxEqAbs(@as(f32, 0.5), mover.orientations[1].penalty, 1e-6);
}

test "amide flipper swaps O and N positions" {
    const allocator = testing.allocator;

    const atoms = [_]Atom{
        .{ .pos = .{ .x = 1.5, .y = 0.0, .z = 0.0 } }, // 0: O
        .{ .pos = .{ .x = 0.0, .y = 1.5, .z = 0.0 } }, // 1: N
        .{ .pos = .{ .x = 0.2, .y = 2.3, .z = 0.5 } }, // 2: H1
        .{ .pos = .{ .x = -0.2, .y = 2.3, .z = -0.5 } }, // 3: H2
        .{ .pos = .{ .x = 0.0, .y = 0.0, .z = 0.0 } }, // 4: C
        .{ .pos = .{ .x = -1.0, .y = -1.0, .z = 0.0 } }, // 5: CB
    };

    var mover = try createAmideFlipper(allocator, &atoms, 0, 1, 2, 3, 4, 0, .neutron);
    defer mover.deinit();

    const orient0 = mover.orientations[0];
    const orient1 = mover.orientations[1];

    // O position in orient 0 == N position in orient 1
    try testing.expectApproxEqAbs(orient0.positions[0].x, orient1.positions[1].x, 1e-6);
    try testing.expectApproxEqAbs(orient0.positions[0].y, orient1.positions[1].y, 1e-6);
    try testing.expectApproxEqAbs(orient0.positions[0].z, orient1.positions[1].z, 1e-6);

    // N position in orient 0 == O position in orient 1
    try testing.expectApproxEqAbs(orient0.positions[1].x, orient1.positions[0].x, 1e-6);
    try testing.expectApproxEqAbs(orient0.positions[1].y, orient1.positions[0].y, 1e-6);
    try testing.expectApproxEqAbs(orient0.positions[1].z, orient1.positions[0].z, 1e-6);
}

test "his flipper has 4 orientations" {
    const allocator = testing.allocator;

    // Simple imidazole ring geometry
    const atoms = [_]Atom{
        .{ .pos = .{ .x = 0.0, .y = 1.38, .z = 0.0 } }, // 0: ND1
        .{ .pos = .{ .x = 1.19, .y = -0.38, .z = 0.0 } }, // 1: CD2
        .{ .pos = .{ .x = 1.21, .y = 0.97, .z = 0.0 } }, // 2: CE1
        .{ .pos = .{ .x = 0.0, .y = -1.38, .z = 0.0 } }, // 3: NE2
        .{ .pos = .{ .x = -0.9, .y = 2.0, .z = 0.0 } }, // 4: HD1
        .{ .pos = .{ .x = -0.9, .y = -2.0, .z = 0.0 } }, // 5: HE2
    };

    var mover = try createHisFlipper(allocator, &atoms, 0, 1, 2, 3, null, 4, 5, null, null, 3, .neutron, false, true);
    defer mover.deinit();

    try testing.expectEqual(@as(usize, 4), mover.orientations.len);
}

test "his flipper penalties match spec" {
    const allocator = testing.allocator;

    const atoms = [_]Atom{
        .{ .pos = .{ .x = 0.0, .y = 1.38, .z = 0.0 } }, // 0: ND1
        .{ .pos = .{ .x = 1.19, .y = -0.38, .z = 0.0 } }, // 1: CD2
        .{ .pos = .{ .x = 1.21, .y = 0.97, .z = 0.0 } }, // 2: CE1
        .{ .pos = .{ .x = 0.0, .y = -1.38, .z = 0.0 } }, // 3: NE2
        .{ .pos = .{ .x = -0.9, .y = 2.0, .z = 0.0 } }, // 4: HD1
        .{ .pos = .{ .x = -0.9, .y = -2.0, .z = 0.0 } }, // 5: HE2
    };

    var mover = try createHisFlipper(allocator, &atoms, 0, 1, 2, 3, null, 4, 5, null, null, 3, .neutron, false, true);
    defer mover.deinit();

    const expected_penalties = [4]f32{ 0.00, 0.00, 0.50, 0.50 };
    for (mover.orientations, 0..) |o, i| {
        try testing.expectApproxEqAbs(expected_penalties[i], o.penalty, 1e-6);
    }
}

test "his flipper orientations have chemistry flags" {
    const allocator = testing.allocator;

    const atoms = [_]Atom{
        .{ .pos = .{ .x = 0.0, .y = 1.38, .z = 0.0 } }, // 0: ND1
        .{ .pos = .{ .x = 1.19, .y = -0.38, .z = 0.0 } }, // 1: CD2
        .{ .pos = .{ .x = 1.21, .y = 0.97, .z = 0.0 } }, // 2: CE1
        .{ .pos = .{ .x = 0.0, .y = -1.38, .z = 0.0 } }, // 3: NE2
        .{ .pos = .{ .x = -0.9, .y = 2.0, .z = 0.0 } }, // 4: HD1
        .{ .pos = .{ .x = -0.9, .y = -2.0, .z = 0.0 } }, // 5: HE2
    };

    var mover = try createHisFlipper(allocator, &atoms, 0, 1, 2, 3, null, 4, 5, null, null, 3, .neutron, false, true);
    defer mover.deinit();

    // All 4 orientations should have flags
    for (mover.orientations) |o| {
        try testing.expect(o.flags != null);
        try testing.expectEqual(@as(usize, 8), o.flags.?.len);
    }

    // Orient 0: HIE (HE2 only) → ND1=acceptor (not donor), NE2=donor
    const flags0 = mover.orientations[0].flags.?;
    try testing.expect(flags0[0].acceptor); // ND1 acceptor
    try testing.expect(!flags0[0].donor); // ND1 not donor
    try testing.expect(flags0[3].donor); // NE2 donor
    try testing.expect(!flags0[3].acceptor); // NE2 not acceptor

    // Orient 1: HID (HD1 only) → ND1=donor, NE2=acceptor
    const flags1 = mover.orientations[1].flags.?;
    try testing.expect(flags1[0].donor); // ND1 donor
    try testing.expect(!flags1[0].acceptor); // ND1 not acceptor
    try testing.expect(flags1[3].acceptor); // NE2 acceptor
    try testing.expect(!flags1[3].donor); // NE2 not donor

    // No HIP orientations — all orientations have exactly one absent H
    for (mover.orientations) |o| {
        const hd1_absent = mover_mod.isAbsentH(.{ .pos = o.positions[4], .is_added = true });
        const he2_absent = mover_mod.isAbsentH(.{ .pos = o.positions[5], .is_added = true });
        // Exactly one H should be absent (HID xor HIE, never HIP)
        try testing.expect(hd1_absent != he2_absent);
    }
}

test "carboxyl flipper puts the proton on one oxygen at a time" {
    const allocator = testing.allocator;
    const atoms = [_]Atom{
        .{ .pos = .{ .x = 1.2, .y = 0.7, .z = 0.0 } }, // 0: OD1
        .{ .pos = .{ .x = -1.2, .y = 0.7, .z = 0.0 } }, // 1: OD2
        .{ .pos = .{ .x = 0.0, .y = 0.0, .z = 0.0 } }, // 2: CG
        .{ .pos = .{ .x = 1.5, .y = 1.5, .z = 0.0 } }, // 3: HD1
        .{ .pos = Mover.ABSENT_H_POS }, // 4: HD2
    };
    var mover = try createCarboxylFlipper(allocator, &atoms, 0, 1, 2, 3, 4, 7, .neutron);
    defer mover.deinit();
    try testing.expectEqual(mover_mod.MoverKind.carboxyl_flip, mover.kind);
    try testing.expectEqual(@as(u16, 2), mover.nOrientations());
    for (mover.orientations, 0..) |o, i| {
        const h1_absent = mover_mod.isAbsentPos(o.positions[2]);
        const h2_absent = mover_mod.isAbsentPos(o.positions[3]);
        try testing.expect(h1_absent != h2_absent);
        try testing.expectEqual(i == 1, h1_absent);
        // The protonated oxygen is the donor.
        try testing.expectEqual(!h1_absent, o.flags.?[0].donor);
        try testing.expectEqual(!h2_absent, o.flags.?[1].donor);
        // O-H bond length.
        const h = if (h1_absent) o.positions[3] else o.positions[2];
        const parent = if (h1_absent) o.positions[1] else o.positions[0];
        try testing.expectApproxEqAbs(@as(f32, 0.97), h.sub(parent).length(), 0.05);
    }
}

test "charged His flipper keeps both ring H in both flip states" {
    const allocator = testing.allocator;
    const atoms = [_]Atom{
        .{ .pos = .{ .x = 1.0, .y = 0.0, .z = 0.0 } }, // 0: ND1
        .{ .pos = .{ .x = -0.5, .y = 1.2, .z = 0.0 } }, // 1: CD2
        .{ .pos = .{ .x = 0.8, .y = 1.3, .z = 0.0 } }, // 2: CE1
        .{ .pos = .{ .x = 0.0, .y = 2.0, .z = 0.0 } }, // 3: NE2
        .{ .pos = .{ .x = 2.0, .y = -0.3, .z = 0.0 } }, // 4: HD1
        .{ .pos = .{ .x = -0.3, .y = 3.0, .z = 0.0 } }, // 5: HE2
    };
    var mover = try createHisFlipper(allocator, &atoms, 0, 1, 2, 3, null, 4, 5, null, null, 3, .neutron, true, true);
    defer mover.deinit();
    try testing.expectEqual(@as(u16, 2), mover.nOrientations());
    for (mover.orientations) |o| {
        try testing.expect(!mover_mod.isAbsentPos(o.positions[4]));
        try testing.expect(!mover_mod.isAbsentPos(o.positions[5]));
        try testing.expect(o.flags.?[0].positive and o.flags.?[3].positive);
    }
    try testing.expect(mover.orientations[1].penalty > mover.orientations[0].penalty);
}

test "his flipper moves HD2/HE1 on flip and uses CG for HD1 geometry" {
    const allocator = testing.allocator;
    // Regular pentagon-like imidazole ring in XY plane:
    // CG at (-1.1, 0), ND1 at (-0.3, 1.15), CE1 at (1.0, 0.7), NE2 at (1.0, -0.7), CD2 at (-0.3, -1.15)
    const cg = Vec3(f32){ .x = -1.10, .y = 0.00, .z = 0.0 };
    const nd1 = Vec3(f32){ .x = -0.30, .y = 1.15, .z = 0.0 };
    const ce1 = Vec3(f32){ .x = 1.00, .y = 0.70, .z = 0.0 };
    const ne2 = Vec3(f32){ .x = 1.00, .y = -0.70, .z = 0.0 };
    const cd2 = Vec3(f32){ .x = -0.30, .y = -1.15, .z = 0.0 };
    const hd2_orig = computeRingCH(cd2, cg, ne2, .neutron);
    const he1_orig = computeRingCH(ce1, nd1, ne2, .neutron);
    const hd1_orig = computeRingNH(nd1, ce1, cg, .neutron);
    const he2_orig = computeRingNH(ne2, ce1, cd2, .neutron);

    const atoms = [_]Atom{
        .{ .pos = nd1 }, // 0: ND1
        .{ .pos = cd2 }, // 1: CD2
        .{ .pos = ce1 }, // 2: CE1
        .{ .pos = ne2 }, // 3: NE2
        .{ .pos = cg }, // 4: CG
        .{ .pos = hd1_orig }, // 5: HD1
        .{ .pos = he2_orig }, // 6: HE2
        .{ .pos = hd2_orig }, // 7: HD2
        .{ .pos = he1_orig }, // 8: HE1
    };

    var mover = try createHisFlipper(allocator, &atoms, 0, 1, 2, 3, 4, 5, 6, 7, 8, 1, .neutron, false, true);
    defer mover.deinit();

    // Orientation 3 (HID_FLIP): ND1 moves to CD2, CD2 moves to ND1, CE1 moves to NE2, NE2 moves to CE1.
    const o3 = mover.orientations[3];
    // HD2 must now be bonded (~1.08 A) to flipped CD2 (old ND1), NOT old CD2.
    try testing.expectApproxEqAbs(@as(f32, 1.08), o3.positions[6].distance(o3.positions[1]), 0.02);
    // HE1 must now be bonded (~1.08 A) to flipped CE1 (old NE2), NOT old CE1.
    try testing.expectApproxEqAbs(@as(f32, 1.08), o3.positions[7].distance(o3.positions[2]), 0.02);
    // HD1 must be far from HD2 (no fake 0.3 A clash) and bisect CE1_f & CG symmetrically.
    try testing.expect(o3.positions[4].distance(o3.positions[6]) > 2.5);
    const v_ce1 = o3.positions[2].sub(o3.positions[0]).normalize();
    const v_cg = cg.sub(o3.positions[0]).normalize();
    const v_hd1 = o3.positions[4].sub(o3.positions[0]).normalize();
    try testing.expectApproxEqAbs(v_hd1.dot(v_ce1), v_hd1.dot(v_cg), 1e-4);

    // No-flip neutral HIS keeps 2 unflipped orientations (HIE, HID).
    var nf = try createHisFlipper(allocator, &atoms, 0, 1, 2, 3, 4, 5, 6, 7, 8, 1, .neutron, false, false);
    defer nf.deinit();
    try testing.expectEqual(@as(u16, 2), nf.nOrientations());
}

test "carboxyl flipper places syn 109.5 deg OH with donor+acceptor oxygen" {
    const allocator = testing.allocator;
    const atoms = [_]Atom{
        .{ .pos = .{ .x = 1.08, .y = 0.62, .z = 0.0 } }, // 0: OD1
        .{ .pos = .{ .x = -1.08, .y = 0.62, .z = 0.0 } }, // 1: OD2
        .{ .pos = .{ .x = 0.0, .y = 0.0, .z = 0.0 } }, // 2: CG
        .{ .pos = .{ .x = 1.0, .y = 1.5, .z = 0.0 } }, // 3: HD1
        .{ .pos = Mover.ABSENT_H_POS }, // 4: HD2
    };
    var mover = try createCarboxylFlipper(allocator, &atoms, 0, 1, 2, 3, 4, 1, .neutron);
    defer mover.deinit();

    // Check C-O-H angle ≈ 109.5 deg and syn orientation (closer to partner O than anti ~3.1 A).
    const h1 = mover.orientations[0].positions[2];
    const v_co = atoms[2].pos.sub(atoms[0].pos).normalize();
    const v_oh = h1.sub(atoms[0].pos).normalize();
    const cos_ang = v_co.dot(v_oh);
    const deg = std.math.acos(std.math.clamp(cos_ang, -1.0, 1.0)) * 180.0 / std.math.pi;
    try testing.expectApproxEqAbs(@as(f32, 109.5), deg, 1.0);
    try testing.expect(h1.distance(atoms[1].pos) < 2.5);
    // Protonated hydroxyl oxygen is both donor and acceptor.
    try testing.expect(mover.orientations[0].flags.?[0].donor);
    try testing.expect(mover.orientations[0].flags.?[0].acceptor);
}
