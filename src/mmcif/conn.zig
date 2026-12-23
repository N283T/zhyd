//! Inter-residue connection parsing: _struct_conn and _pdbx_entity_branch_link.

const std = @import("std");
const Allocator = std.mem.Allocator;

const cif = @import("../cif.zig");
const model_mod = @import("../model.zig");
const bond_mod = @import("../model/bond.zig");

const Model = model_mod.Model;

/// Key for looking up a Model atom index from CIF identifiers.
pub const AtomLookupKey = struct {
    label_asym_id: []const u8,
    seq_id: []const u8,
    atom_name: []const u8,
};

/// Hash context for AtomLookupKey using Wyhash with null-byte separators.
pub const AtomLookupContext = struct {
    pub fn hash(_: AtomLookupContext, key: AtomLookupKey) u64 {
        var hasher = std.hash.Wyhash.init(0);
        hasher.update(key.label_asym_id);
        hasher.update(&[_]u8{0});
        hasher.update(key.seq_id);
        hasher.update(&[_]u8{0});
        hasher.update(key.atom_name);
        return hasher.final();
    }

    pub fn eql(_: AtomLookupContext, a: AtomLookupKey, b: AtomLookupKey) bool {
        return std.mem.eql(u8, a.label_asym_id, b.label_asym_id) and
            std.mem.eql(u8, a.seq_id, b.seq_id) and
            std.mem.eql(u8, a.atom_name, b.atom_name);
    }
};

/// HashMap from (label_asym_id, label_seq_id, atom_name) to Model atom index.
pub const AtomLookup = std.HashMap(AtomLookupKey, u32, AtomLookupContext, 80);

/// Build an AtomLookup from a pre-parsed CIF block.
/// Row index in the _atom_site loop == Model atom index (same order as parseModel).
/// For altloc atoms, only the first occurrence is indexed.
/// Also registers auth_seq_id entries for branched entities (label_seq_id == ".").
pub fn buildAtomLookup(allocator: Allocator, block: *const cif.Block) !AtomLookup {
    const loop = block.findLoop("_atom_site.Cartn_x") orelse return error.NoAtomSiteLoop;

    const col_asym = loop.findTag("_atom_site.label_asym_id") orelse return error.MissingRequiredField;
    const col_seq = loop.findTag("_atom_site.label_seq_id") orelse return error.MissingRequiredField;
    const col_atom = loop.findTag("_atom_site.label_atom_id") orelse return error.MissingRequiredField;
    const col_auth_seq = loop.findTag("_atom_site.auth_seq_id");

    var lookup = AtomLookup.initContext(allocator, AtomLookupContext{});
    errdefer lookup.deinit();

    const nrows = loop.length();
    try lookup.ensureTotalCapacity(@intCast(nrows));

    for (0..nrows) |row| {
        const asym = cif.asString(loop.val(row, col_asym) orelse continue);
        const seq = cif.asString(loop.val(row, col_seq) orelse continue);
        const atom = cif.asString(loop.val(row, col_atom) orelse continue);

        const idx: u32 = @intCast(row);

        // Primary key: label_asym_id + seq_id + atom_name
        // getOrPut skips duplicates (altloc), only first occurrence is indexed.
        const key = AtomLookupKey{
            .label_asym_id = asym,
            .seq_id = seq,
            .atom_name = atom,
        };
        const gop = try lookup.getOrPut(key);
        if (!gop.found_existing) {
            gop.value_ptr.* = idx;
        }

        // Also register auth_seq_id entry for branched entities (label_seq_id == ".")
        if (seq.len == 0) {
            if (col_auth_seq) |c| {
                const auth_seq = cif.asString(loop.val(row, c) orelse ".");
                if (auth_seq.len > 0) {
                    const auth_key = AtomLookupKey{
                        .label_asym_id = asym,
                        .seq_id = auth_seq,
                        .atom_name = atom,
                    };
                    const auth_gop = try lookup.getOrPut(auth_key);
                    if (!auth_gop.found_existing) {
                        auth_gop.value_ptr.* = idx;
                    }
                }
            }
        }
    }

    return lookup;
}

/// Build an AtomLookup for a specific row range within the _atom_site loop.
/// Values stored are local indices: (row - row_start), so they map to the
/// corresponding Model's atom array. Used for multi-model support.
pub fn buildAtomLookupForRange(allocator: Allocator, block: *const cif.Block, row_start: u32, row_end: u32) !AtomLookup {
    const loop = block.findLoop("_atom_site.Cartn_x") orelse return error.NoAtomSiteLoop;

    const col_asym = loop.findTag("_atom_site.label_asym_id") orelse return error.MissingRequiredField;
    const col_seq = loop.findTag("_atom_site.label_seq_id") orelse return error.MissingRequiredField;
    const col_atom = loop.findTag("_atom_site.label_atom_id") orelse return error.MissingRequiredField;
    const col_auth_seq = loop.findTag("_atom_site.auth_seq_id");

    var lookup = AtomLookup.initContext(allocator, AtomLookupContext{});
    errdefer lookup.deinit();

    const n = row_end - row_start;
    try lookup.ensureTotalCapacity(@intCast(n));

    for (row_start..row_end) |row| {
        const asym = cif.asString(loop.val(row, col_asym) orelse continue);
        const seq = cif.asString(loop.val(row, col_seq) orelse continue);
        const atom_name = cif.asString(loop.val(row, col_atom) orelse continue);

        const idx: u32 = @intCast(row - row_start);

        const key = AtomLookupKey{
            .label_asym_id = asym,
            .seq_id = seq,
            .atom_name = atom_name,
        };
        const gop = try lookup.getOrPut(key);
        if (!gop.found_existing) {
            gop.value_ptr.* = idx;
        }

        if (seq.len == 0) {
            if (col_auth_seq) |c| {
                const auth_seq = cif.asString(loop.val(row, c) orelse ".");
                if (auth_seq.len > 0) {
                    const auth_key = AtomLookupKey{
                        .label_asym_id = asym,
                        .seq_id = auth_seq,
                        .atom_name = atom_name,
                    };
                    const auth_gop = try lookup.getOrPut(auth_key);
                    if (!auth_gop.found_existing) {
                        auth_gop.value_ptr.* = idx;
                    }
                }
            }
        }
    }

    return lookup;
}

/// Returns true if the connection type should be treated as a structural bond
/// for hydrogen placement purposes: covale*, disulf, or metalc.
/// metalc (metal coordination) bonds are included so that coordinating atoms
/// (e.g. CYS SG, HIS NE2) receive the bonded_inter_residue flag and are
/// excluded from hydrogen placement.
pub fn isCovalentConnType(conn_type: []const u8) bool {
    var buf: [32]u8 = undefined;
    const len = @min(conn_type.len, buf.len);
    for (0..len) |i| {
        buf[i] = std.ascii.toLower(conn_type[i]);
    }
    const lower = buf[0..len];
    if (std.mem.startsWith(u8, lower, "covale")) return true;
    if (std.mem.eql(u8, lower, "disulf")) return true;
    if (std.mem.eql(u8, lower, "metalc")) return true; // metal coordination bonds
    return false;
}

fn applyStructConnRow(
    mdl: *Model,
    lookup: *const AtomLookup,
    conn_type: []const u8,
    sym1: []const u8,
    sym2: []const u8,
    asym1: []const u8,
    seq1: []const u8,
    auth_seq1: ?[]const u8,
    atom1: []const u8,
    asym2: []const u8,
    seq2: []const u8,
    auth_seq2: ?[]const u8,
    atom2: []const u8,
    order_str: []const u8,
) !void {
    if (!isCovalentConnType(conn_type)) return;

    const eff_seq1 = if (seq1.len == 0) (auth_seq1 orelse return) else seq1;
    const eff_seq2 = if (seq2.len == 0) (auth_seq2 orelse return) else seq2;

    const idx1 = lookup.get(.{ .label_asym_id = asym1, .seq_id = eff_seq1, .atom_name = atom1 });
    const idx2 = lookup.get(.{ .label_asym_id = asym2, .seq_id = eff_seq2, .atom_name = atom2 });

    // For inter-symmetry bonds (sym1 != sym2), do not add a bogus direct ASU
    // bond edge, but still mark ASU partner atoms as bonded_inter_residue so
    // crystallographic symmetry-mate disulfides/metal links do not get spurious H.
    const is_inter_symmetry = sym1.len > 0 and sym2.len > 0 and !std.mem.eql(u8, sym1, sym2);
    if (is_inter_symmetry) {
        if (idx1) |a1| mdl.atoms.items[a1].flags.bonded_inter_residue = true;
        if (idx2) |a2| mdl.atoms.items[a2].flags.bonded_inter_residue = true;
        return;
    }

    const a1 = idx1 orelse return;
    const a2 = idx2 orelse return;
    const order = bond_mod.BondOrder.fromString(order_str);

    try mdl.bonds.append(mdl.allocator, bond_mod.Bond{
        .atom_1 = a1,
        .atom_2 = a2,
        .order = order,
        .source = .struct_conn,
    });

    mdl.atoms.items[a1].flags.bonded_inter_residue = true;
    mdl.atoms.items[a2].flags.bonded_inter_residue = true;
}

/// Parse _struct_conn (both loop_ and single-row key-value pair forms) and add
/// inter-residue bonds to Model.bonds. Sets bonded_inter_residue = true on partner atoms.
pub fn parseStructConn(mdl: *Model, block: *const cif.Block, lookup: *const AtomLookup) !void {
    if (block.findLoop("_struct_conn.conn_type_id")) |sc| {
        const col_type = sc.findTag("_struct_conn.conn_type_id") orelse return error.MissingRequiredField;
        const col_asym1 = sc.findTag("_struct_conn.ptnr1_label_asym_id") orelse return error.MissingRequiredField;
        const col_seq1 = sc.findTag("_struct_conn.ptnr1_label_seq_id") orelse return error.MissingRequiredField;
        const col_atom1 = sc.findTag("_struct_conn.ptnr1_label_atom_id") orelse return error.MissingRequiredField;
        const col_asym2 = sc.findTag("_struct_conn.ptnr2_label_asym_id") orelse return error.MissingRequiredField;
        const col_seq2 = sc.findTag("_struct_conn.ptnr2_label_seq_id") orelse return error.MissingRequiredField;
        const col_atom2 = sc.findTag("_struct_conn.ptnr2_label_atom_id") orelse return error.MissingRequiredField;
        const col_sym1 = sc.findTag("_struct_conn.ptnr1_symmetry");
        const col_sym2 = sc.findTag("_struct_conn.ptnr2_symmetry");
        const col_order = sc.findTag("_struct_conn.pdbx_value_order");
        const col_auth_seq1 = sc.findTag("_struct_conn.ptnr1_auth_seq_id");
        const col_auth_seq2 = sc.findTag("_struct_conn.ptnr2_auth_seq_id");

        const nrows = sc.length();
        for (0..nrows) |row| {
            const conn_type = cif.asString(sc.val(row, col_type) orelse continue);
            const sym1 = if (col_sym1) |c| cif.asString(sc.val(row, c) orelse ".") else "";
            const sym2 = if (col_sym2) |c| cif.asString(sc.val(row, c) orelse ".") else "";
            const asym1 = cif.asString(sc.val(row, col_asym1) orelse continue);
            const seq1 = cif.asString(sc.val(row, col_seq1) orelse continue);
            const atom1 = cif.asString(sc.val(row, col_atom1) orelse continue);
            const asym2 = cif.asString(sc.val(row, col_asym2) orelse continue);
            const seq2 = cif.asString(sc.val(row, col_seq2) orelse continue);
            const atom2 = cif.asString(sc.val(row, col_atom2) orelse continue);
            const auth_seq1 = if (col_auth_seq1) |c| (if (sc.val(row, c)) |v| cif.asString(v) else null) else null;
            const auth_seq2 = if (col_auth_seq2) |c| (if (sc.val(row, c)) |v| cif.asString(v) else null) else null;
            const order_str = if (col_order) |c| cif.asString(sc.val(row, c) orelse ".") else "";

            try applyStructConnRow(mdl, lookup, conn_type, sym1, sym2, asym1, seq1, auth_seq1, atom1, asym2, seq2, auth_seq2, atom2, order_str);
        }
        return;
    }

    // Single-row _struct_conn encoded as key-value pairs (common in mmCIF when there is 1 link).
    const conn_type_val = block.findValue("_struct_conn.conn_type_id") orelse return;
    const asym1_val = block.findValue("_struct_conn.ptnr1_label_asym_id") orelse return;
    const seq1_val = block.findValue("_struct_conn.ptnr1_label_seq_id") orelse return;
    const atom1_val = block.findValue("_struct_conn.ptnr1_label_atom_id") orelse return;
    const asym2_val = block.findValue("_struct_conn.ptnr2_label_asym_id") orelse return;
    const seq2_val = block.findValue("_struct_conn.ptnr2_label_seq_id") orelse return;
    const atom2_val = block.findValue("_struct_conn.ptnr2_label_atom_id") orelse return;

    const sym1 = if (block.findValue("_struct_conn.ptnr1_symmetry")) |v| cif.asString(v) else "";
    const sym2 = if (block.findValue("_struct_conn.ptnr2_symmetry")) |v| cif.asString(v) else "";
    const auth_seq1 = if (block.findValue("_struct_conn.ptnr1_auth_seq_id")) |v| cif.asString(v) else null;
    const auth_seq2 = if (block.findValue("_struct_conn.ptnr2_auth_seq_id")) |v| cif.asString(v) else null;
    const order_str = if (block.findValue("_struct_conn.pdbx_value_order")) |v| cif.asString(v) else "";

    try applyStructConnRow(
        mdl,
        lookup,
        cif.asString(conn_type_val),
        sym1,
        sym2,
        cif.asString(asym1_val),
        cif.asString(seq1_val),
        auth_seq1,
        cif.asString(atom1_val),
        cif.asString(asym2_val),
        cif.asString(seq2_val),
        auth_seq2,
        cif.asString(atom2_val),
        order_str,
    );
}

fn applyBranchLinkRow(
    mdl: *Model,
    lookup: *const AtomLookup,
    entity_to_asyms: *const std.StringHashMap(std.ArrayListUnmanaged([]const u8)),
    entity_id: []const u8,
    num1_str: []const u8,
    num2_str: []const u8,
    atom_name1: []const u8,
    atom_name2: []const u8,
    leaving_name1: ?[]const u8,
    leaving_name2: ?[]const u8,
) !void {
    const asyms = entity_to_asyms.get(entity_id) orelse return;

    for (asyms.items) |asym_id| {
        const idx1 = lookup.get(.{
            .label_asym_id = asym_id,
            .seq_id = num1_str,
            .atom_name = atom_name1,
        }) orelse continue;
        const idx2 = lookup.get(.{
            .label_asym_id = asym_id,
            .seq_id = num2_str,
            .atom_name = atom_name2,
        }) orelse continue;

        try mdl.bonds.append(mdl.allocator, bond_mod.Bond{
            .atom_1 = idx1,
            .atom_2 = idx2,
            .order = .single,
            .source = .branch_link,
        });

        const leaving_idx1 = if (leaving_name1) |ln|
            (if (ln.len > 0) lookup.get(.{ .label_asym_id = asym_id, .seq_id = num1_str, .atom_name = ln }) else null) orelse idx1
        else
            idx1;
        mdl.atoms.items[leaving_idx1].flags.bonded_inter_residue = true;

        const leaving_idx2 = if (leaving_name2) |ln|
            (if (ln.len > 0) lookup.get(.{ .label_asym_id = asym_id, .seq_id = num2_str, .atom_name = ln }) else null) orelse idx2
        else
            idx2;
        mdl.atoms.items[leaving_idx2].flags.bonded_inter_residue = true;
    }
}

/// Parse _pdbx_entity_branch_link (loop_ or single-row pair) and add branch bonds to Model.bonds.
/// Sets bonded_inter_residue = true on the leaving atoms of each bond partner.
/// If the leaving atom is not present in the model (e.g. the hydrogen was never
/// modeled), the flag falls back to the bonding atom instead.
pub fn parseBranchLinks(allocator: Allocator, mdl: *Model, block: *const cif.Block, lookup: *const AtomLookup) !void {
    const loop_opt = block.findLoop("_pdbx_entity_branch_link.link_id") orelse
        block.findLoop("_pdbx_entity_branch_link.entity_id");
    const has_pair = loop_opt == null and
        (block.findValue("_pdbx_entity_branch_link.entity_id") != null);
    if (loop_opt == null and !has_pair) return;

    // Build entity_id -> [asym_id] mapping from mdl.chains
    var entity_to_asyms = std.StringHashMap(std.ArrayListUnmanaged([]const u8)).init(allocator);
    defer {
        var it = entity_to_asyms.valueIterator();
        while (it.next()) |list| {
            list.deinit(allocator);
        }
        entity_to_asyms.deinit();
    }

    for (mdl.chains.items) |*chain| {
        const entity_id = chain.entityIdSlice();
        const asym_id = chain.labelSlice();
        if (entity_id.len == 0) continue;

        const gop = try entity_to_asyms.getOrPut(entity_id);
        if (!gop.found_existing) {
            gop.value_ptr.* = .empty;
        }
        try gop.value_ptr.append(allocator, asym_id);
    }

    if (loop_opt) |loop| {
        const col_entity = loop.findTag("_pdbx_entity_branch_link.entity_id") orelse return error.MissingRequiredField;
        const col_num1 = loop.findTag("_pdbx_entity_branch_link.entity_branch_list_num_1") orelse return error.MissingRequiredField;
        const col_num2 = loop.findTag("_pdbx_entity_branch_link.entity_branch_list_num_2") orelse return error.MissingRequiredField;
        const col_atom1 = loop.findTag("_pdbx_entity_branch_link.atom_id_1") orelse return error.MissingRequiredField;
        const col_atom2 = loop.findTag("_pdbx_entity_branch_link.atom_id_2") orelse return error.MissingRequiredField;
        const col_leaving1 = loop.findTag("_pdbx_entity_branch_link.leaving_atom_id_1");
        const col_leaving2 = loop.findTag("_pdbx_entity_branch_link.leaving_atom_id_2");

        const nrows = loop.length();
        for (0..nrows) |row| {
            const entity_id = cif.asString(loop.val(row, col_entity) orelse continue);
            const num1_str = cif.asString(loop.val(row, col_num1) orelse continue);
            const num2_str = cif.asString(loop.val(row, col_num2) orelse continue);
            const atom_name1 = cif.asString(loop.val(row, col_atom1) orelse continue);
            const atom_name2 = cif.asString(loop.val(row, col_atom2) orelse continue);
            const leaving_name1 = if (col_leaving1) |c| (if (loop.val(row, c)) |v| cif.asString(v) else null) else null;
            const leaving_name2 = if (col_leaving2) |c| (if (loop.val(row, c)) |v| cif.asString(v) else null) else null;

            try applyBranchLinkRow(mdl, lookup, &entity_to_asyms, entity_id, num1_str, num2_str, atom_name1, atom_name2, leaving_name1, leaving_name2);
        }
        return;
    }

    // Single-row pair form
    const entity_id = cif.asString(block.findValue("_pdbx_entity_branch_link.entity_id") orelse return);
    const num1_str = cif.asString(block.findValue("_pdbx_entity_branch_link.entity_branch_list_num_1") orelse return);
    const num2_str = cif.asString(block.findValue("_pdbx_entity_branch_link.entity_branch_list_num_2") orelse return);
    const atom_name1 = cif.asString(block.findValue("_pdbx_entity_branch_link.atom_id_1") orelse return);
    const atom_name2 = cif.asString(block.findValue("_pdbx_entity_branch_link.atom_id_2") orelse return);
    const leaving_name1 = if (block.findValue("_pdbx_entity_branch_link.leaving_atom_id_1")) |v| cif.asString(v) else null;
    const leaving_name2 = if (block.findValue("_pdbx_entity_branch_link.leaving_atom_id_2")) |v| cif.asString(v) else null;

    try applyBranchLinkRow(mdl, lookup, &entity_to_asyms, entity_id, num1_str, num2_str, atom_name1, atom_name2, leaving_name1, leaving_name2);
}

// ── Tests ─────────────────────────────────────────────────────────────────────

const testing = std.testing;

test "buildAtomLookup resolves atom indices" {
    const mmcif = @import("../mmcif.zig");
    const source = @embedFile("../test_data/disulfide.cif");
    var doc = cif.readString(testing.allocator, source) catch unreachable;
    defer doc.deinit();
    const block = &doc.blocks.items[0];

    var mdl = try mmcif.parseModel(testing.allocator, source);
    defer mdl.deinit();

    var lookup = try buildAtomLookup(testing.allocator, block);
    defer lookup.deinit();

    // SG of CYS residue 1 (seq_id=1) should be atom index 5
    const sg1 = lookup.get(.{ .label_asym_id = "A", .seq_id = "1", .atom_name = "SG" });
    try testing.expect(sg1 != null);
    try testing.expectEqual(@as(u32, 5), sg1.?);

    // SG of CYS residue 2 (seq_id=2) should be atom index 11
    const sg2 = lookup.get(.{ .label_asym_id = "A", .seq_id = "2", .atom_name = "SG" });
    try testing.expect(sg2 != null);
    try testing.expectEqual(@as(u32, 11), sg2.?);
}

test "parseStructConn disulfide bond" {
    const mmcif = @import("../mmcif.zig");
    const source = @embedFile("../test_data/disulfide.cif");
    var doc = cif.readString(testing.allocator, source) catch unreachable;
    defer doc.deinit();
    const block = &doc.blocks.items[0];

    var mdl = try mmcif.parseModel(testing.allocator, source);
    defer mdl.deinit();

    var lookup = try buildAtomLookup(testing.allocator, block);
    defer lookup.deinit();

    try parseStructConn(&mdl, block, &lookup);

    // Should have 1 bond (disulfide SG-SG)
    try testing.expectEqual(@as(usize, 1), mdl.bonds.items.len);
    const bond = mdl.bonds.items[0];
    try testing.expectEqual(bond_mod.BondSource.struct_conn, bond.source);

    // Both SG atoms should have bonded_inter_residue flag
    try testing.expect(mdl.atoms.items[bond.atom_1].flags.bonded_inter_residue);
    try testing.expect(mdl.atoms.items[bond.atom_2].flags.bonded_inter_residue);
}

test "parseBranchLinks glycan bond" {
    const mmcif = @import("../mmcif.zig");
    const source = @embedFile("../test_data/branch_link.cif");
    var doc = cif.readString(testing.allocator, source) catch unreachable;
    defer doc.deinit();
    const block = &doc.blocks.items[0];

    var mdl = try mmcif.parseModel(testing.allocator, source);
    defer mdl.deinit();

    var lookup = try buildAtomLookup(testing.allocator, block);
    defer lookup.deinit();

    try parseBranchLinks(testing.allocator, &mdl, block, &lookup);

    // Should have 1 bond (NAG O4 — GAL C1)
    try testing.expectEqual(@as(usize, 1), mdl.bonds.items.len);
    const bond = mdl.bonds.items[0];
    try testing.expectEqual(bond_mod.BondSource.branch_link, bond.source);

    // Leaving atoms should have bonded_inter_residue flag.
    // leaving_atom_id_1=HO4 is absent in model -> falls back to bonding atom O4 (index 1).
    // leaving_atom_id_2=O1 is present at index 3.
    try testing.expect(mdl.atoms.items[1].flags.bonded_inter_residue); // NAG O4 (leaving fallback)
    try testing.expect(mdl.atoms.items[3].flags.bonded_inter_residue); // GAL O1 (leaving)
}

test "isCovalentConnType accepts covalent types" {
    try testing.expect(isCovalentConnType("disulf"));
    try testing.expect(isCovalentConnType("DISULF"));
    try testing.expect(isCovalentConnType("Disulf"));
    try testing.expect(isCovalentConnType("covale"));
    try testing.expect(isCovalentConnType("COVALE"));
    try testing.expect(isCovalentConnType("covale_base"));
    try testing.expect(isCovalentConnType("covale_phosph"));
    try testing.expect(isCovalentConnType("metalc"));
    try testing.expect(isCovalentConnType("METALC"));
    try testing.expect(isCovalentConnType("Metalc"));
}

test "isCovalentConnType rejects non-covalent types" {
    try testing.expect(!isCovalentConnType("hydrog"));
    try testing.expect(!isCovalentConnType("mismat"));
    try testing.expect(!isCovalentConnType("saltbr"));
    try testing.expect(!isCovalentConnType(""));
}

test "parseStructConn skips non-covalent connections" {
    const mmcif = @import("../mmcif.zig");
    const source = @embedFile("../test_data/disulfide_with_hbond.cif");
    var doc = cif.readString(testing.allocator, source) catch unreachable;
    defer doc.deinit();
    const block = &doc.blocks.items[0];

    var mdl = try mmcif.parseModel(testing.allocator, source);
    defer mdl.deinit();

    var lookup = try buildAtomLookup(testing.allocator, block);
    defer lookup.deinit();

    try parseStructConn(&mdl, block, &lookup);

    // Should have exactly 1 bond (disulfide SG-SG), hydrogen bond must be skipped
    try testing.expectEqual(@as(usize, 1), mdl.bonds.items.len);

    // Verify the bond is the disulfide (SG-SG), not the hydrogen bond (N-O)
    const bond = mdl.bonds.items[0];
    const a1 = mdl.atoms.items[bond.atom_1];
    const a2 = mdl.atoms.items[bond.atom_2];
    try testing.expectEqualStrings("SG", a1.nameSlice());
    try testing.expectEqualStrings("SG", a2.nameSlice());
}

test "buildAtomLookupForRange returns local indices" {
    const source = @embedFile("../test_data/multi_model.cif");
    var doc = try cif.readString(testing.allocator, source);
    defer doc.deinit();
    const block = &doc.blocks.items[0];

    // Model 2 occupies rows 4-8 in the _atom_site loop
    var lookup = try buildAtomLookupForRange(testing.allocator, block, 4, 8);
    defer lookup.deinit();

    // First atom of model 2 (row 4) should map to local index 0
    const key_n = AtomLookupKey{
        .label_asym_id = "A",
        .seq_id = "1",
        .atom_name = "N",
    };
    const idx = lookup.get(key_n);
    try testing.expect(idx != null);
    try testing.expectEqual(@as(u32, 0), idx.?);

    // Second atom (row 5) should map to local index 1
    const key_ca = AtomLookupKey{
        .label_asym_id = "A",
        .seq_id = "1",
        .atom_name = "CA",
    };
    const idx_ca = lookup.get(key_ca);
    try testing.expect(idx_ca != null);
    try testing.expectEqual(@as(u32, 1), idx_ca.?);
}

test "parseStructConn parses single-row key-value pair form" {
    const mmcif = @import("../mmcif.zig");
    const source =
        \\data_SINGLE_CONN
        \\_struct_conn.id disulf1
        \\_struct_conn.conn_type_id disulf
        \\_struct_conn.ptnr1_label_asym_id A
        \\_struct_conn.ptnr1_label_seq_id 1
        \\_struct_conn.ptnr1_label_atom_id SG
        \\_struct_conn.ptnr2_label_asym_id A
        \\_struct_conn.ptnr2_label_seq_id 2
        \\_struct_conn.ptnr2_label_atom_id SG
        \\loop_
        \\_atom_site.group_PDB
        \\_atom_site.id
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_comp_id
        \\_atom_site.label_asym_id
        \\_atom_site.label_seq_id
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\_atom_site.occupancy
        \\_atom_site.B_iso_or_equiv
        \\_atom_site.label_alt_id
        \\_atom_site.auth_asym_id
        \\ATOM 1 S SG CYS A 1 0.0 0.0 0.0 1.0 10.0 . A
        \\ATOM 2 S SG CYS A 2 2.0 0.0 0.0 1.0 10.0 . A
    ;
    var doc = try cif.readString(testing.allocator, source);
    defer doc.deinit();
    var mdl = try mmcif.parseModel(testing.allocator, source);
    defer mdl.deinit();
    var lookup = try buildAtomLookup(testing.allocator, &doc.blocks.items[0]);
    defer lookup.deinit();

    try parseStructConn(&mdl, &doc.blocks.items[0], &lookup);
    try testing.expectEqual(@as(usize, 1), mdl.bonds.items.len);
    try testing.expect(mdl.atoms.items[0].flags.bonded_inter_residue);
    try testing.expect(mdl.atoms.items[1].flags.bonded_inter_residue);
}
