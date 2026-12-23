//! C ABI interface for zhyd library.
//!
//! Provides C-compatible functions callable from Python (via cffi/ctypes), C,
//! or other languages without spawning a subprocess.

const std = @import("std");
const zhyd = @import("zhyd");
const build_options = @import("build_options");

const Allocator = std.mem.Allocator;

/// Thread-safe C allocator used for opaque handles and returned output buffers.
const c_allocator = std.heap.c_allocator;

threadlocal var tls_threaded: std.Io.Threaded = .init_single_threaded;

fn defaultIo() std.Io {
    return tls_threaded.io();
}

// =============================================================================
// Error Codes & Last-Error Buffer
// =============================================================================

pub const ZHYD_OK: c_int = 0;
pub const ZHYD_ERROR_INVALID_INPUT: c_int = -1;
pub const ZHYD_ERROR_OUT_OF_MEMORY: c_int = -2;
pub const ZHYD_ERROR_FILE_IO: c_int = -3;
pub const ZHYD_ERROR_PARSE: c_int = -4;
pub const ZHYD_ERROR_PROCESSING: c_int = -5;
pub const ZHYD_ERROR_NO_FILES: c_int = -6;
pub const ZHYD_ERROR_SOME_FAILED: c_int = -7;
pub const ZHYD_ERROR_UNSUPPORTED: c_int = -8;

/// Version of the C ABI returned by `zhyd_abi_version()`.
/// Bump together with `_EXPECTED_ABI_VERSION` in `python/zhyd/_ffi.py`
/// whenever an exported function signature or struct layout changes.
const ABI_VERSION: c_int = 1;

const VERSION_Z: [:0]const u8 = build_options.version ++ "";

threadlocal var tls_last_error: [512]u8 = @splat(0);

fn clearLastError() void {
    tls_last_error[0] = 0;
}

fn setLastError(comptime fmt: []const u8, args: anytype) void {
    const written = std.fmt.bufPrint(tls_last_error[0 .. tls_last_error.len - 1], fmt, args) catch |err| switch (err) {
        error.NoSpaceLeft => tls_last_error[0 .. tls_last_error.len - 1],
    };
    tls_last_error[written.len] = 0;
}

fn mapError(err: anyerror, comptime context: []const u8) c_int {
    setLastError("{s}: {s}", .{ context, @errorName(err) });
    return switch (err) {
        error.OutOfMemory => ZHYD_ERROR_OUT_OF_MEMORY,
        error.FileNotFound,
        error.AccessDenied,
        error.IsDir,
        error.NotDir,
        error.PathAlreadyExists,
        error.NoSpaceLeft,
        error.InputOutput,
        error.BrokenPipe,
        error.NameTooLong,
        => ZHYD_ERROR_FILE_IO,
        error.NoFilesFound => ZHYD_ERROR_NO_FILES,
        error.SomeFilesFailed => ZHYD_ERROR_SOME_FAILED,
        error.NoBlocks,
        error.NoAtomSiteLoop,
        error.MissingCoordinateField,
        error.MissingRequiredField,
        error.InvalidCoordinateValue,
        error.CifParseError,
        error.NoMatchingModels,
        => ZHYD_ERROR_PARSE,
        else => ZHYD_ERROR_PROCESSING,
    };
}

// =============================================================================
// Enum Constants
// =============================================================================

pub const ZHYD_FORMAT_AUTO: c_int = 0;
pub const ZHYD_FORMAT_MMCIF: c_int = 1;
pub const ZHYD_FORMAT_PDB: c_int = 2;

pub const ZHYD_BOND_MODE_NEUTRON: c_int = 0;
pub const ZHYD_BOND_MODE_XRAY: c_int = 1;

pub const ZHYD_ISOTOPE_HYDROGEN: c_int = 0;
pub const ZHYD_ISOTOPE_DEUTERIUM: c_int = 1;

pub const ZHYD_NTERM_AUTO: c_int = 0;
pub const ZHYD_NTERM_AGGRESSIVE: c_int = 1;
pub const ZHYD_NTERM_NEUTRAL: c_int = 2;

pub const ZHYD_PKA_ENGINE_DEFAULT: c_int = 0;
pub const ZHYD_PKA_ENGINE_EMPIRICAL: c_int = 1;
pub const ZHYD_PKA_ENGINE_BUILTIN: c_int = 2;
pub const ZHYD_PKA_ENGINE_PROPKA: c_int = 3;

pub const ZHYD_EMPIRICAL_MODE_ZHYD: c_int = 0;
pub const ZHYD_EMPIRICAL_MODE_PARITY: c_int = 1;

// =============================================================================
// Opaque Handles & C Structs
// =============================================================================

pub const ZhydDict = struct {
    dict: zhyd.ccd.ComponentDict,
};

pub const ZhydRunOptions = extern struct {
    /// 0 = auto (from filename), 1 = mmcif, 2 = pdb
    format: c_int = ZHYD_FORMAT_AUTO,
    no_opt: u8 = 0,
    no_flip: u8 = 0,
    strip_h: u8 = 0,
    validate: u8 = 0,
    quiet: u8 = 1,
    water_enabled: u8 = 0,
    water_phantom: u8 = 0,
    water_has_max_b: u8 = 0,
    water_has_min_occ: u8 = 0,
    water_has_metal_cutoff: u8 = 0,
    water_max_b: f32 = 40.0,
    water_min_occ: f32 = 0.66,
    water_metal_cutoff: f32 = 3.2,
    /// 0 = neutron, 1 = xray
    bond_mode: c_int = ZHYD_BOND_MODE_NEUTRON,
    /// 0 = hydrogen, 1 = deuterium
    isotope: c_int = ZHYD_ISOTOPE_HYDROGEN,
    /// 0 = auto, 1 = aggressive, 2 = neutral
    nterm_mode: c_int = ZHYD_NTERM_AUTO,
    has_ph: u8 = 0,
    ph: f32 = 7.0,
    /// 0 = zhyd, 1 = parity
    ph_mode: c_int = ZHYD_EMPIRICAL_MODE_ZHYD,
    /// 0 = all models, -1 = first model, >0 = specific 1-based model number
    model_num: i32 = 0,
    /// 0 = auto
    opt_threads: u32 = 0,
    /// Optional borrowed CCD dictionary handle
    dict: ?*const ZhydDict = null,
    /// Optional borrowed SDF topology dictionary handle
    sdf_dict: ?*const ZhydDict = null,
    /// Optional path to protonation override JSON/TSV file
    protonation_path: ?[*:0]const u8 = null,
    /// Optional path to fix-orientation override file
    fix_path: ?[*:0]const u8 = null,
    /// Optional path to write mover log JSON (file API only)
    json_path: ?[*:0]const u8 = null,
    /// Optional path to write applied protonation state JSON (file API only)
    state_json_path: ?[*:0]const u8 = null,
    /// Non-zero to also return applied protonation state JSON in memory (buffer API)
    want_state_json: u8 = 0,
    /// Non-zero to also return mover log JSON in memory (buffer API)
    want_log_json: u8 = 0,
};

pub const ZhydProcessStats = extern struct {
    n_placed: u32 = 0,
    n_residues: u32 = 0,
    n_skipped_existing: u32 = 0,
    n_skipped_inter_residue: u32 = 0,
    n_skipped_missing_ref: u32 = 0,
    n_skipped_quality_filter: u32 = 0,
    n_distance_derived: u32 = 0,
    n_movers: u32 = 0,
    n_singletons: u32 = 0,
    n_brute_force: u32 = 0,
    n_vertex_cut: u32 = 0,
    n_elimination: u32 = 0,
};

pub const ZhydBatchStats = extern struct {
    total_files: u32 = 0,
    successful: u32 = 0,
    failed: u32 = 0,
    threads: u32 = 0,
    total_time_ns: u64 = 0,
};

pub const ZhydPkaOptions = extern struct {
    /// 0 = default, 1 = empirical, 2 = builtin, 3 = propka
    engine: c_int = ZHYD_PKA_ENGINE_DEFAULT,
    /// 0 = zhyd, 1 = parity
    empirical_mode: c_int = ZHYD_EMPIRICAL_MODE_ZHYD,
    /// 0 = auto (from filename), 1 = mmcif, 2 = pdb
    format: c_int = ZHYD_FORMAT_AUTO,
    /// 0 = all models, -1 = first model, >0 = specific model number
    model_num: i32 = 0,
    /// 0 = auto, 1 = aggressive, 2 = neutral
    nterm_mode: c_int = ZHYD_NTERM_AUTO,
    determinants: u8 = 0,
    model_only: u8 = 0,
    propka_keep_waters: u8 = 0,
    /// Optional path to custom parameter JSON
    parameters_path: ?[*:0]const u8 = null,
};

// =============================================================================
// Internal Conversion Helpers
// =============================================================================

fn parseFormat(code: c_int, fallback_name: []const u8) !zhyd.run.InputFormat {
    return switch (code) {
        ZHYD_FORMAT_AUTO => zhyd.run.detectFormat(fallback_name),
        ZHYD_FORMAT_MMCIF => .mmcif,
        ZHYD_FORMAT_PDB => .pdb,
        else => {
            setLastError("invalid format code: {d}", .{code});
            return error.InvalidInput;
        },
    };
}

fn parseBondMode(code: c_int) !zhyd.place.BondLengthMode {
    return switch (code) {
        ZHYD_BOND_MODE_NEUTRON => .neutron,
        ZHYD_BOND_MODE_XRAY => .xray,
        else => {
            setLastError("invalid bond_mode code: {d}", .{code});
            return error.InvalidInput;
        },
    };
}

fn parseIsotope(code: c_int) !zhyd.place.OutputIsotope {
    return switch (code) {
        ZHYD_ISOTOPE_HYDROGEN => .hydrogen,
        ZHYD_ISOTOPE_DEUTERIUM => .deuterium,
        else => {
            setLastError("invalid isotope code: {d}", .{code});
            return error.InvalidInput;
        },
    };
}

fn parseNtermMode(code: c_int) !zhyd.place.NtermMode {
    return switch (code) {
        ZHYD_NTERM_AUTO => .auto,
        ZHYD_NTERM_AGGRESSIVE => .aggressive,
        ZHYD_NTERM_NEUTRAL => .neutral,
        else => {
            setLastError("invalid nterm_mode code: {d}", .{code});
            return error.InvalidInput;
        },
    };
}

fn parseEmpiricalMode(code: c_int) !zhyd.pka_empirical.Mode {
    return switch (code) {
        ZHYD_EMPIRICAL_MODE_ZHYD => .zhyd,
        ZHYD_EMPIRICAL_MODE_PARITY => .parity,
        else => {
            setLastError("invalid empirical_mode code: {d}", .{code});
            return error.InvalidInput;
        },
    };
}

fn parseModelFilter(model_num: i32) !zhyd.run.ModelFilter {
    if (model_num == 0) return .all;
    if (model_num == -1) return .first;
    if (model_num > 0) return .{ .specific = @intCast(model_num) };
    setLastError("invalid model_num: {d} (expected 0=all, -1=first, or >0)", .{model_num});
    return error.InvalidInput;
}

fn buildWaterConfig(opts: ZhydRunOptions) !zhyd.place.WaterConfig {
    var cfg = zhyd.place.WaterConfig{
        .enabled = opts.water_enabled != 0 or opts.water_phantom != 0,
        .phantom = opts.water_phantom != 0,
    };
    if (opts.water_has_max_b != 0) {
        if (!std.math.isFinite(opts.water_max_b) or opts.water_max_b < 0.0) {
            setLastError("water_max_b must be finite and non-negative", .{});
            return error.InvalidInput;
        }
        cfg.b_factor_cutoff = opts.water_max_b;
    }
    if (opts.water_has_min_occ != 0) {
        if (!std.math.isFinite(opts.water_min_occ) or opts.water_min_occ < 0.0 or opts.water_min_occ > 1.0) {
            setLastError("water_min_occ must be in [0, 1]", .{});
            return error.InvalidInput;
        }
        cfg.occupancy_cutoff = opts.water_min_occ;
    }
    if (opts.water_has_metal_cutoff != 0) {
        if (!std.math.isFinite(opts.water_metal_cutoff) or opts.water_metal_cutoff < 0.0) {
            setLastError("water_metal_cutoff must be finite and non-negative", .{});
            return error.InvalidInput;
        }
        cfg.metal_cutoff = opts.water_metal_cutoff;
    }
    return cfg;
}

fn buildProcessConfig(opts: ZhydRunOptions, input_name: []const u8, output_path: ?[]const u8) !zhyd.run.ProcessConfig {
    const format = try parseFormat(opts.format, input_name);
    const bond_mode = try parseBondMode(opts.bond_mode);
    const isotope = try parseIsotope(opts.isotope);
    const nterm_mode = try parseNtermMode(opts.nterm_mode);
    const ph_mode = try parseEmpiricalMode(opts.ph_mode);
    const model_filter = try parseModelFilter(opts.model_num);
    const water = try buildWaterConfig(opts);

    var ph_opt: ?f32 = null;
    if (opts.has_ph != 0) {
        if (!std.math.isFinite(opts.ph)) {
            setLastError("ph must be finite", .{});
            return error.InvalidInput;
        }
        ph_opt = opts.ph;
    }

    return .{
        .input_path = input_name,
        .output_path = output_path,
        .dict = if (opts.dict) |d| &d.dict else null,
        .sdf_dict = if (opts.sdf_dict) |d| &d.dict else null,
        .json_path = if (opts.json_path) |p| std.mem.span(p) else null,
        .state_json_path = if (opts.state_json_path) |p| std.mem.span(p) else null,
        .json_version = build_options.version,
        .no_opt = opts.no_opt != 0,
        .no_flip = opts.no_flip != 0,
        .validate_flag = opts.validate != 0,
        .opt_threads = opts.opt_threads,
        .quiet = opts.quiet != 0,
        .water = water,
        .bond_policy = .{ .mode = bond_mode, .output_isotope = isotope },
        .nterm_mode = nterm_mode,
        .protonation_path = if (opts.protonation_path) |p| std.mem.span(p) else null,
        .ph = ph_opt,
        .ph_mode = ph_mode,
        .fix_path = if (opts.fix_path) |p| std.mem.span(p) else null,
        .strip_h = opts.strip_h != 0,
        .format = format,
        .model_filter = model_filter,
    };
}

fn fillProcessStats(res: zhyd.run.ProcessResult) ZhydProcessStats {
    return .{
        .n_placed = res.n_placed,
        .n_residues = res.n_residues,
        .n_skipped_existing = res.n_skipped_existing,
        .n_skipped_inter_residue = res.n_skipped_inter_residue,
        .n_skipped_missing_ref = res.n_skipped_missing_ref,
        .n_skipped_quality_filter = res.n_skipped_quality_filter,
        .n_distance_derived = res.n_distance_derived,
        .n_movers = res.n_movers,
        .n_singletons = res.n_singletons,
        .n_brute_force = res.n_brute_force,
        .n_vertex_cut = res.n_vertex_cut,
        .n_elimination = res.n_elimination,
    };
}

fn handoffSlice(slice: []u8, out_ptr: *?[*]u8, out_len: *usize) void {
    if (slice.len == 0) {
        c_allocator.free(slice);
        out_ptr.* = null;
        out_len.* = 0;
    } else {
        out_ptr.* = slice.ptr;
        out_len.* = slice.len;
    }
}

const ResolvedPka = struct {
    options: zhyd.pka_run.Options,
    parsed_params: ?std.json.Parsed(zhyd.pka.Parameters) = null,
    parsed_overrides: ?std.json.Parsed(zhyd.pka_empirical.params.Overrides) = null,

    fn deinit(self: *ResolvedPka) void {
        if (self.parsed_params) |*p| p.deinit();
        if (self.parsed_overrides) |*p| p.deinit();
    }
};

fn resolvePkaOptions(allocator: Allocator, opts: ZhydPkaOptions) !ResolvedPka {
    const model_only = opts.model_only != 0;
    const engine: zhyd.pka_run.Engine = switch (opts.engine) {
        ZHYD_PKA_ENGINE_DEFAULT => if (model_only) .builtin else zhyd.pka_run.Engine.default(),
        ZHYD_PKA_ENGINE_EMPIRICAL => .empirical,
        ZHYD_PKA_ENGINE_BUILTIN => .builtin,
        ZHYD_PKA_ENGINE_PROPKA => .propka,
        else => {
            setLastError("invalid pKa engine code: {d}", .{opts.engine});
            return error.InvalidInput;
        },
    };
    if (engine == .propka and !zhyd.pka_propka.available) {
        setLastError("PROPKA engine is not compiled in; rebuild with -Dpropka=true", .{});
        return error.Unsupported;
    }
    if (model_only and engine != .builtin) {
        setLastError("model_only applies to engine='builtin' only", .{});
        return error.InvalidInput;
    }

    const empirical_mode = try parseEmpiricalMode(opts.empirical_mode);
    const model_filter = try parseModelFilter(opts.model_num);
    const nterm_mode = try parseNtermMode(opts.nterm_mode);

    if (opts.determinants != 0 and engine != .empirical) {
        setLastError("determinants applies to engine='empirical' only", .{});
        return error.InvalidInput;
    }
    if (opts.parameters_path != null and !(engine == .builtin or (engine == .empirical and empirical_mode == .zhyd))) {
        setLastError("parameters_path applies to engine='builtin' or engine='empirical' with empirical_mode='zhyd'", .{});
        return error.InvalidInput;
    }

    var resolved = ResolvedPka{ .options = .{ .engine = engine } };
    errdefer resolved.deinit();

    if (opts.parameters_path) |p| {
        const path = std.mem.span(p);
        const json = try zhyd.run.readFile(allocator, path);
        defer allocator.free(json);
        if (engine == .empirical) {
            resolved.parsed_overrides = zhyd.pka_empirical.params.parseOverrides(allocator, json) catch |err| {
                setLastError("invalid parameter overrides '{s}': {s}", .{ path, @errorName(err) });
                return error.InvalidInput;
            };
        } else {
            resolved.parsed_params = zhyd.pka.parseParameters(allocator, json) catch |err| {
                setLastError("invalid parameters '{s}': {s}", .{ path, @errorName(err) });
                return error.InvalidInput;
            };
        }
    }

    const parameters: zhyd.pka.Parameters = if (resolved.parsed_params) |p| p.value else .{};
    resolved.options = .{
        .engine = engine,
        .model_filter = model_filter,
        .prediction_config = .{
            .parameters = parameters,
            .include_structure_terms = !model_only,
            .include_coupling = !model_only,
        },
        .propka_options = .{ .keep_waters = opts.propka_keep_waters != 0 },
        .empirical_options = .{
            .mode = empirical_mode,
            .nterm_mode = nterm_mode,
            .overrides = if (resolved.parsed_overrides) |p| p.value else null,
            .determinants = opts.determinants != 0,
        },
    };
    return resolved;
}

// =============================================================================
// Exported Metadata & Memory Management
// =============================================================================

export fn zhyd_version() [*:0]const u8 {
    return VERSION_Z.ptr;
}

export fn zhyd_abi_version() c_int {
    return ABI_VERSION;
}

export fn zhyd_has_propka() u8 {
    return if (zhyd.pka_propka.available) 1 else 0;
}

export fn zhyd_last_error() [*:0]const u8 {
    return @ptrCast(&tls_last_error);
}

export fn zhyd_free_buffer(ptr: ?[*]u8, len: usize) void {
    if (ptr) |p| {
        if (len > 0) c_allocator.free(p[0..len]);
    }
}

// =============================================================================
// Exported Dictionary API
// =============================================================================

export fn zhyd_dict_load_file(path: ?[*:0]const u8, out_dict: ?*?*ZhydDict) c_int {
    clearLastError();
    const path_c = path orelse {
        setLastError("path must not be null", .{});
        return ZHYD_ERROR_INVALID_INPUT;
    };
    const out = out_dict orelse {
        setLastError("out_dict must not be null", .{});
        return ZHYD_ERROR_INVALID_INPUT;
    };
    out.* = null;

    const path_slice = std.mem.span(path_c);
    const source = zhyd.run.readFile(c_allocator, path_slice) catch |err| {
        return mapError(err, "failed to read dictionary");
    };
    defer c_allocator.free(source);

    var dict = zhyd.ccd_binary.loadDict(c_allocator, source) catch |err| {
        return mapError(err, "failed to parse CCD dictionary");
    };
    errdefer dict.deinit();

    const handle = c_allocator.create(ZhydDict) catch {
        setLastError("out of memory allocating dictionary handle", .{});
        return ZHYD_ERROR_OUT_OF_MEMORY;
    };
    handle.* = .{ .dict = dict };
    out.* = handle;
    return ZHYD_OK;
}

export fn zhyd_dict_load_sdf_file(path: ?[*:0]const u8, out_dict: ?*?*ZhydDict) c_int {
    clearLastError();
    const path_c = path orelse {
        setLastError("path must not be null", .{});
        return ZHYD_ERROR_INVALID_INPUT;
    };
    const out = out_dict orelse {
        setLastError("out_dict must not be null", .{});
        return ZHYD_ERROR_INVALID_INPUT;
    };
    out.* = null;

    const path_slice = std.mem.span(path_c);
    const source = zhyd.run.readFile(c_allocator, path_slice) catch |err| {
        return mapError(err, "failed to read SDF dictionary");
    };
    defer c_allocator.free(source);

    var dict = zhyd.sdf.parseSdf(c_allocator, source) catch |err| {
        return mapError(err, "failed to parse SDF dictionary");
    };
    errdefer dict.deinit();

    const handle = c_allocator.create(ZhydDict) catch {
        setLastError("out of memory allocating SDF dictionary handle", .{});
        return ZHYD_ERROR_OUT_OF_MEMORY;
    };
    handle.* = .{ .dict = dict };
    out.* = handle;
    return ZHYD_OK;
}

export fn zhyd_dict_count(dict: ?*const ZhydDict) usize {
    const d = dict orelse return 0;
    return d.dict.components.count();
}

export fn zhyd_dict_destroy(dict: ?*ZhydDict) void {
    const d = dict orelse return;
    d.dict.deinit();
    c_allocator.destroy(d);
}

export fn zhyd_compile_dict(
    input_path: ?[*:0]const u8,
    output_path: ?[*:0]const u8,
    out_n_components: ?*usize,
) c_int {
    clearLastError();
    const in_c = input_path orelse {
        setLastError("input_path must not be null", .{});
        return ZHYD_ERROR_INVALID_INPUT;
    };
    const out_c = output_path orelse {
        setLastError("output_path must not be null", .{});
        return ZHYD_ERROR_INVALID_INPUT;
    };

    const in_slice = std.mem.span(in_c);
    const out_slice = std.mem.span(out_c);

    const source = zhyd.run.readFile(c_allocator, in_slice) catch |err| {
        return mapError(err, "failed to read input dictionary");
    };
    defer c_allocator.free(source);

    if (zhyd.ccd_binary.isBinaryDict(source)) {
        setLastError("input is already a compiled binary dictionary", .{});
        return ZHYD_ERROR_INVALID_INPUT;
    }

    var dict = zhyd.ccd.parseComponentDict(c_allocator, source) catch |err| {
        return mapError(err, "failed to parse CCD dictionary");
    };
    defer dict.deinit();

    const io = defaultIo();
    const file = std.Io.Dir.cwd().createFile(io, out_slice, .{}) catch |err| {
        return mapError(err, "failed to create output dictionary");
    };
    defer file.close(io);

    var write_buf: [65536]u8 = undefined;
    var fw = file.writer(io, &write_buf);
    zhyd.ccd_binary.writeDict(&fw.interface, &dict) catch |err| {
        std.Io.Dir.cwd().deleteFile(io, out_slice) catch {};
        return mapError(err, "failed to write binary dictionary");
    };
    fw.interface.flush() catch |err| {
        std.Io.Dir.cwd().deleteFile(io, out_slice) catch {};
        return mapError(err, "failed to flush binary dictionary");
    };

    if (out_n_components) |n| n.* = dict.components.count();
    return ZHYD_OK;
}

// =============================================================================
// Exported Hydrogen Placement API
// =============================================================================

export fn zhyd_add_hydrogens_buffer(
    input_ptr: ?[*]const u8,
    input_len: usize,
    input_name: ?[*:0]const u8,
    options: ?*const ZhydRunOptions,
    out_ptr: ?*?[*]u8,
    out_len: ?*usize,
    state_json_ptr: ?*?[*]u8,
    state_json_len: ?*usize,
    log_json_ptr: ?*?[*]u8,
    log_json_len: ?*usize,
    out_stats: ?*ZhydProcessStats,
) c_int {
    clearLastError();
    const out_p = out_ptr orelse {
        setLastError("out_ptr must not be null", .{});
        return ZHYD_ERROR_INVALID_INPUT;
    };
    const out_l = out_len orelse {
        setLastError("out_len must not be null", .{});
        return ZHYD_ERROR_INVALID_INPUT;
    };
    out_p.* = null;
    out_l.* = 0;
    if (state_json_ptr) |p| p.* = null;
    if (state_json_len) |l| l.* = 0;
    if (log_json_ptr) |p| p.* = null;
    if (log_json_len) |l| l.* = 0;

    if (input_len == 0 or input_ptr == null) {
        setLastError("input buffer must be non-empty", .{});
        return ZHYD_ERROR_INVALID_INPUT;
    }

    const opts = if (options) |o| o.* else ZhydRunOptions{};
    const name_slice = if (input_name) |n| std.mem.span(n) else "<memory>.cif";

    const proc_config = buildProcessConfig(opts, name_slice, null) catch |err| switch (err) {
        error.InvalidInput => return ZHYD_ERROR_INVALID_INPUT,
    };

    const want_state = opts.want_state_json != 0 and state_json_ptr != null and state_json_len != null;
    const want_log = opts.want_log_json != 0 and log_json_ptr != null and log_json_len != null;

    const source = input_ptr.?[0..input_len];
    const buf_out = zhyd.run.processSourceToBuffer(c_allocator, proc_config, source, want_state, want_log) catch |err| {
        return mapError(err, "hydrogen placement failed");
    };

    handoffSlice(buf_out.output, out_p, out_l);
    if (buf_out.state_json) |s| {
        handoffSlice(s, state_json_ptr.?, state_json_len.?);
    }
    if (buf_out.log_json) |l| {
        handoffSlice(l, log_json_ptr.?, log_json_len.?);
    }
    if (out_stats) |st| st.* = fillProcessStats(buf_out.result);
    return ZHYD_OK;
}

export fn zhyd_add_hydrogens_file(
    input_path: ?[*:0]const u8,
    output_path: ?[*:0]const u8,
    options: ?*const ZhydRunOptions,
    out_stats: ?*ZhydProcessStats,
) c_int {
    clearLastError();
    const in_c = input_path orelse {
        setLastError("input_path must not be null", .{});
        return ZHYD_ERROR_INVALID_INPUT;
    };
    const out_c = output_path orelse {
        setLastError("output_path must not be null", .{});
        return ZHYD_ERROR_INVALID_INPUT;
    };

    const opts = if (options) |o| o.* else ZhydRunOptions{};
    const in_slice = std.mem.span(in_c);
    const out_slice = std.mem.span(out_c);

    const proc_config = buildProcessConfig(opts, in_slice, out_slice) catch |err| switch (err) {
        error.InvalidInput => return ZHYD_ERROR_INVALID_INPUT,
    };

    const result = zhyd.run.processFile(c_allocator, proc_config) catch |err| {
        return mapError(err, "hydrogen placement failed");
    };

    if (out_stats) |st| st.* = fillProcessStats(result);
    return ZHYD_OK;
}

export fn zhyd_batch_dir(
    input_dir: ?[*:0]const u8,
    output_dir: ?[*:0]const u8,
    options: ?*const ZhydRunOptions,
    n_threads: u32,
    gzip_output: u8,
    jsonl_path: ?[*:0]const u8,
    dict_path: ?[*:0]const u8,
    sdf_path: ?[*:0]const u8,
    out_stats: ?*ZhydBatchStats,
) c_int {
    clearLastError();
    const in_c = input_dir orelse {
        setLastError("input_dir must not be null", .{});
        return ZHYD_ERROR_INVALID_INPUT;
    };

    const opts = if (options) |o| o.* else ZhydRunOptions{};
    const bond_mode = parseBondMode(opts.bond_mode) catch return ZHYD_ERROR_INVALID_INPUT;
    const isotope = parseIsotope(opts.isotope) catch return ZHYD_ERROR_INVALID_INPUT;
    const nterm_mode = parseNtermMode(opts.nterm_mode) catch return ZHYD_ERROR_INVALID_INPUT;
    const ph_mode = parseEmpiricalMode(opts.ph_mode) catch return ZHYD_ERROR_INVALID_INPUT;
    const model_filter = parseModelFilter(opts.model_num) catch return ZHYD_ERROR_INVALID_INPUT;
    const water = buildWaterConfig(opts) catch return ZHYD_ERROR_INVALID_INPUT;

    var ph_opt: ?f32 = null;
    if (opts.has_ph != 0) {
        if (!std.math.isFinite(opts.ph)) {
            setLastError("ph must be finite", .{});
            return ZHYD_ERROR_INVALID_INPUT;
        }
        ph_opt = opts.ph;
    }

    const config = zhyd.batch.BatchConfig{
        .input_dir = std.mem.span(in_c),
        .output_dir = if (output_dir) |od| std.mem.span(od) else null,
        .dict_path = if (dict_path) |p| std.mem.span(p) else null,
        .sdf_path = if (sdf_path) |p| std.mem.span(p) else null,
        .jsonl_path = if (jsonl_path) |p| std.mem.span(p) else null,
        .n_threads = n_threads,
        .no_opt = opts.no_opt != 0,
        .no_flip = opts.no_flip != 0,
        .quiet = opts.quiet != 0,
        .json_version = build_options.version,
        .water = water,
        .bond_policy = .{ .mode = bond_mode, .output_isotope = isotope },
        .nterm_mode = nterm_mode,
        .protonation_path = if (opts.protonation_path) |p| std.mem.span(p) else null,
        .ph = ph_opt,
        .ph_mode = ph_mode,
        .fix_path = if (opts.fix_path) |p| std.mem.span(p) else null,
        .strip_h = opts.strip_h != 0,
        .gzip_output = gzip_output != 0,
        .model_filter = model_filter,
        .show_timing = false,
    };

    var result = zhyd.batch.runWithResult(
        c_allocator,
        config,
        if (opts.dict) |d| &d.dict else null,
        if (opts.sdf_dict) |d| &d.dict else null,
    ) catch |err| {
        return mapError(err, "batch processing failed");
    };
    defer result.deinit();

    if (out_stats) |st| {
        st.* = .{
            .total_files = result.total_files,
            .successful = result.successful,
            .failed = result.failed,
            .threads = result.threads,
            .total_time_ns = result.total_time_ns,
        };
    }

    if (result.failed > 0) {
        setLastError("{d} of {d} files failed during batch processing", .{ result.failed, result.total_files });
        return ZHYD_ERROR_SOME_FAILED;
    }
    return ZHYD_OK;
}

// =============================================================================
// Exported pKa Prediction API
// =============================================================================

export fn zhyd_predict_pka_buffer(
    input_ptr: ?[*]const u8,
    input_len: usize,
    input_name: ?[*:0]const u8,
    options: ?*const ZhydPkaOptions,
    out_json_ptr: ?*?[*]u8,
    out_json_len: ?*usize,
    out_n_sites: ?*u32,
) c_int {
    clearLastError();
    const out_p = out_json_ptr orelse {
        setLastError("out_json_ptr must not be null", .{});
        return ZHYD_ERROR_INVALID_INPUT;
    };
    const out_l = out_json_len orelse {
        setLastError("out_json_len must not be null", .{});
        return ZHYD_ERROR_INVALID_INPUT;
    };
    out_p.* = null;
    out_l.* = 0;

    if (input_len == 0 or input_ptr == null) {
        setLastError("input buffer must be non-empty", .{});
        return ZHYD_ERROR_INVALID_INPUT;
    }

    const opts = if (options) |o| o.* else ZhydPkaOptions{};
    const name_slice = if (input_name) |n| std.mem.span(n) else "<memory>.cif";
    const format = parseFormat(opts.format, name_slice) catch return ZHYD_ERROR_INVALID_INPUT;

    var resolved = resolvePkaOptions(c_allocator, opts) catch |err| return switch (err) {
        error.InvalidInput => ZHYD_ERROR_INVALID_INPUT,
        error.Unsupported => ZHYD_ERROR_UNSUPPORTED,
        else => mapError(err, "failed to configure pKa prediction"),
    };
    defer resolved.deinit();

    var failure = zhyd.pka_run.Failure{};
    var times = zhyd.timing.StageTimes{};
    const buf_res = zhyd.pka_run.processSourceToBuffer(
        c_allocator,
        input_ptr.?[0..input_len],
        name_slice,
        format,
        &resolved.options,
        &failure,
        &times,
    ) catch |err| {
        return mapError(err, "pKa prediction failed");
    };

    handoffSlice(buf_res.json, out_p, out_l);
    if (out_n_sites) |n| n.* = buf_res.summary.n_sites;
    return ZHYD_OK;
}

export fn zhyd_predict_pka_file(
    input_path: ?[*:0]const u8,
    output_path: ?[*:0]const u8,
    options: ?*const ZhydPkaOptions,
    out_json_ptr: ?*?[*]u8,
    out_json_len: ?*usize,
    out_n_sites: ?*u32,
) c_int {
    clearLastError();
    if (out_json_ptr) |p| p.* = null;
    if (out_json_len) |l| l.* = 0;

    const in_c = input_path orelse {
        setLastError("input_path must not be null", .{});
        return ZHYD_ERROR_INVALID_INPUT;
    };
    const in_slice = std.mem.span(in_c);
    const opts = if (options) |o| o.* else ZhydPkaOptions{};
    const format = parseFormat(opts.format, in_slice) catch return ZHYD_ERROR_INVALID_INPUT;

    var resolved = resolvePkaOptions(c_allocator, opts) catch |err| return switch (err) {
        error.InvalidInput => ZHYD_ERROR_INVALID_INPUT,
        error.Unsupported => ZHYD_ERROR_UNSUPPORTED,
        else => mapError(err, "failed to configure pKa prediction"),
    };
    defer resolved.deinit();

    const source = zhyd.pka_run.readInput(c_allocator, in_slice) catch |err| {
        return mapError(err, "failed to read input structure");
    };
    defer c_allocator.free(source);

    var failure = zhyd.pka_run.Failure{};
    var times = zhyd.timing.StageTimes{};

    if (output_path) |out_c| {
        const out_slice = std.mem.span(out_c);
        const want_buf = out_json_ptr != null and out_json_len != null;
        if (want_buf) {
            const buf_res = zhyd.pka_run.processSourceToBuffer(
                c_allocator,
                source,
                in_slice,
                format,
                &resolved.options,
                &failure,
                &times,
            ) catch |err| {
                return mapError(err, "pKa prediction failed");
            };
            const io = defaultIo();
            const file = std.Io.Dir.cwd().createFile(io, out_slice, .{}) catch |err| {
                c_allocator.free(buf_res.json);
                return mapError(err, "failed to create pKa report file");
            };
            defer file.close(io);
            var wbuf: [4096]u8 = undefined;
            var fw = file.writer(io, &wbuf);
            fw.interface.writeAll(buf_res.json) catch |err| {
                c_allocator.free(buf_res.json);
                return mapError(err, "failed to write pKa report file");
            };
            fw.interface.flush() catch |err| {
                c_allocator.free(buf_res.json);
                return mapError(err, "failed to flush pKa report file");
            };
            handoffSlice(buf_res.json, out_json_ptr.?, out_json_len.?);
            if (out_n_sites) |n| n.* = buf_res.summary.n_sites;
            return ZHYD_OK;
        } else {
            const summary = zhyd.pka_run.processSource(
                c_allocator,
                source,
                in_slice,
                out_slice,
                &resolved.options,
                &failure,
                &times,
            ) catch |err| {
                return mapError(err, "pKa prediction failed");
            };
            if (out_n_sites) |n| n.* = summary.n_sites;
            return ZHYD_OK;
        }
    } else {
        const out_p = out_json_ptr orelse {
            setLastError("either output_path or out_json_ptr must be non-null", .{});
            return ZHYD_ERROR_INVALID_INPUT;
        };
        const out_l = out_json_len orelse {
            setLastError("out_json_len must not be null when out_json_ptr is provided", .{});
            return ZHYD_ERROR_INVALID_INPUT;
        };
        const buf_res = zhyd.pka_run.processSourceToBuffer(
            c_allocator,
            source,
            in_slice,
            format,
            &resolved.options,
            &failure,
            &times,
        ) catch |err| {
            return mapError(err, "pKa prediction failed");
        };
        handoffSlice(buf_res.json, out_p, out_l);
        if (out_n_sites) |n| n.* = buf_res.summary.n_sites;
        return ZHYD_OK;
    }
}

// =============================================================================
// Tests
// =============================================================================

const testing = std.testing;

test "c_api: version and abi version" {
    const ver = std.mem.span(zhyd_version());
    try testing.expectEqualStrings(build_options.version, ver);
    try testing.expectEqual(ABI_VERSION, zhyd_abi_version());
}

test "c_api: add_hydrogens_buffer on mmCIF" {
    const cif_data = try zhyd.run.readFile(testing.allocator, "src/test_data/his.cif");
    defer testing.allocator.free(cif_data);

    var opts = ZhydRunOptions{
        .format = ZHYD_FORMAT_MMCIF,
        .want_state_json = 1,
        .want_log_json = 1,
    };
    var out_ptr: ?[*]u8 = null;
    var out_len: usize = 0;
    var state_ptr: ?[*]u8 = null;
    var state_len: usize = 0;
    var log_ptr: ?[*]u8 = null;
    var log_len: usize = 0;
    var stats = ZhydProcessStats{};

    const rc = zhyd_add_hydrogens_buffer(
        cif_data.ptr,
        cif_data.len,
        "his.cif",
        &opts,
        &out_ptr,
        &out_len,
        &state_ptr,
        &state_len,
        &log_ptr,
        &log_len,
        &stats,
    );
    defer zhyd_free_buffer(out_ptr, out_len);
    defer zhyd_free_buffer(state_ptr, state_len);
    defer zhyd_free_buffer(log_ptr, log_len);

    try testing.expectEqual(ZHYD_OK, rc);
    try testing.expect(out_ptr != null and out_len > 0);
    try testing.expect(state_ptr != null and state_len > 0);
    try testing.expect(log_ptr != null and log_len > 0);
    try testing.expect(stats.n_placed > 0);
    try testing.expectEqual(@as(u32, 1), stats.n_residues);
}

test "c_api: predict_pka_buffer on mmCIF" {
    const cif_data = try zhyd.run.readFile(testing.allocator, "src/test_data/his.cif");
    defer testing.allocator.free(cif_data);

    var opts = ZhydPkaOptions{
        .engine = ZHYD_PKA_ENGINE_EMPIRICAL,
        .empirical_mode = ZHYD_EMPIRICAL_MODE_ZHYD,
        .format = ZHYD_FORMAT_MMCIF,
        .determinants = 1,
    };
    var json_ptr: ?[*]u8 = null;
    var json_len: usize = 0;
    var n_sites: u32 = 0;

    const rc = zhyd_predict_pka_buffer(
        cif_data.ptr,
        cif_data.len,
        "his.cif",
        &opts,
        &json_ptr,
        &json_len,
        &n_sites,
    );
    defer zhyd_free_buffer(json_ptr, json_len);

    try testing.expectEqual(ZHYD_OK, rc);
    try testing.expect(json_ptr != null and json_len > 0);
    try testing.expect(n_sites >= 1);
    const json_slice = json_ptr.?[0..json_len];
    try testing.expect(std.mem.indexOf(u8, json_slice, "\"predicted\":") != null);

    // Builtin engine reports HIS + both termini (3 sites) on his.cif
    var builtin_opts = ZhydPkaOptions{
        .engine = ZHYD_PKA_ENGINE_BUILTIN,
        .format = ZHYD_FORMAT_MMCIF,
    };
    var b_ptr: ?[*]u8 = null;
    var b_len: usize = 0;
    var b_sites: u32 = 0;
    const rc2 = zhyd_predict_pka_buffer(
        cif_data.ptr,
        cif_data.len,
        "his.cif",
        &builtin_opts,
        &b_ptr,
        &b_len,
        &b_sites,
    );
    defer zhyd_free_buffer(b_ptr, b_len);
    try testing.expectEqual(ZHYD_OK, rc2);
    try testing.expectEqual(@as(u32, 3), b_sites);
}

test "c_api: invalid inputs return error and populate last_error" {
    var out_ptr: ?[*]u8 = null;
    var out_len: usize = 0;
    const rc = zhyd_add_hydrogens_buffer(null, 0, null, null, &out_ptr, &out_len, null, null, null, null, null);
    try testing.expectEqual(ZHYD_ERROR_INVALID_INPUT, rc);
    try testing.expect(std.mem.span(zhyd_last_error()).len > 0);
}
