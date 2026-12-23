// zbiokit-commons: src/io/gzip.zig @ dfed06c (mode: forked)
//! Gzip I/O via Zig std.compress.flate.
//!
//! Forked from `zbiokit-commons/src/io/gzip.zig @ dfed06c` to preserve zhyd's
//! transparent non-gzip fallback and existing public API (`readGzip`,
//! `readGzipLimit`, `GzipWriter`).

const std = @import("std");
const flate = std.compress.flate;
const Allocator = std.mem.Allocator;

const chunk_size = 64 * 1024;
const gzip_magic = [2]u8{ 0x1f, 0x8b };

/// Default max decompressed size: 1 GB (matches plain file read limit in run.zig)
pub const DEFAULT_MAX_SIZE: usize = 1024 * 1024 * 1024;

/// Returns true if `data` begins with the gzip magic header (0x1f 0x8b).
pub fn isGzip(data: []const u8) bool {
    return data.len >= gzip_magic.len and data[0] == gzip_magic[0] and data[1] == gzip_magic[1];
}

/// Decompress gzip bytes in memory with a custom size limit. Caller owns the returned slice.
/// Supports multi-member / BGZF gzip streams and verifies CRC32 and ISIZE trailers.
/// Non-gzip bytes are duplicated and returned unchanged.
pub fn decompressSliceLimit(allocator: Allocator, data: []const u8, max_size: usize) ![]u8 {
    if (!isGzip(data)) {
        if (data.len > max_size) return error.StreamTooLong;
        return allocator.dupe(u8, data);
    }

    var reader: std.Io.Reader = .fixed(data);
    var window_buf: [flate.max_window_len]u8 = undefined;
    var buf: std.ArrayListUnmanaged(u8) = .empty;
    errdefer buf.deinit(allocator);

    while (true) {
        try readMember(allocator, &reader, &window_buf, &buf, max_size);
        if (!try hasNextMember(&reader)) break;
    }

    return buf.toOwnedSlice(allocator);
}

/// Decompress gzip bytes in memory using DEFAULT_MAX_SIZE. Caller owns the returned slice.
pub fn decompressSlice(allocator: Allocator, data: []const u8) ![]u8 {
    return decompressSliceLimit(allocator, data, DEFAULT_MAX_SIZE);
}

/// Decompress a gzip file. Caller owns the returned slice.
pub fn readGzip(allocator: Allocator, path: []const u8) ![]u8 {
    return readGzipLimit(allocator, path, DEFAULT_MAX_SIZE);
}

/// Decompress a gzip file with a custom size limit. Caller owns the returned slice.
/// Enforces `max_size` before each chunk allocation, supports multi-member / BGZF
/// gzip streams, and verifies per-member CRC32 and ISIZE trailers.
/// Non-gzip files are returned as raw bytes for compatibility with historical transparent reads.
pub fn readGzipLimit(allocator: Allocator, path: []const u8, max_size: usize) ![]u8 {
    // Function-local single-threaded Threaded (not global_single_threaded) so
    // readGzipLimit is safe when called concurrently from batch worker threads.
    var threaded: std.Io.Threaded = .init_single_threaded;
    const io = threaded.io();

    const file = try std.Io.Dir.cwd().openFile(io, path, .{});
    defer file.close(io);

    var magic_buf: [2]u8 = undefined;
    const sniffed = try file.readPositionalAll(io, &magic_buf, 0);
    if (sniffed < 2 or magic_buf[0] != gzip_magic[0] or magic_buf[1] != gzip_magic[1]) {
        return readPlainLimited(allocator, io, &file, max_size);
    }

    var file_buf: [chunk_size]u8 = undefined;
    var file_reader = file.reader(io, &file_buf);
    var window_buf: [flate.max_window_len]u8 = undefined;

    var buf: std.ArrayListUnmanaged(u8) = .empty;
    errdefer buf.deinit(allocator);

    while (true) {
        try readMember(allocator, &file_reader.interface, &window_buf, &buf, max_size);
        if (!try hasNextMember(&file_reader.interface)) break;
    }

    return buf.toOwnedSlice(allocator);
}

fn readPlainLimited(allocator: Allocator, io: std.Io, file: *const std.Io.File, max_size: usize) ![]u8 {
    var file_buf: [chunk_size]u8 = undefined;
    var file_reader = file.reader(io, &file_buf);
    var out: std.Io.Writer.Allocating = .init(allocator);
    errdefer out.deinit();
    var limited = file_reader.interface.limited(.limited(max_size + 1), &.{});
    const n = try limited.interface.streamRemaining(&out.writer);
    if (n > max_size) return error.StreamTooLong;
    return out.toOwnedSlice();
}

fn hasNextMember(input: *std.Io.Reader) !bool {
    const peeked = input.peek(gzip_magic.len) catch |err| switch (err) {
        error.EndOfStream => return if (input.bufferedLen() == 0) false else error.TrailingGzipData,
        error.ReadFailed => return error.ReadFailed,
    };
    if (std.mem.eql(u8, peeked[0..gzip_magic.len], &gzip_magic)) return true;
    return error.TrailingGzipData;
}

fn readMember(
    allocator: Allocator,
    input: *std.Io.Reader,
    window_buf: []u8,
    buf: *std.ArrayListUnmanaged(u8),
    max_size: usize,
) !void {
    var decompress: flate.Decompress = .init(input, .gzip, window_buf);
    var crc = std.hash.Crc32.init();
    const member_start = buf.items.len;

    while (true) {
        if (buf.items.len == max_size) {
            var extra: [1]u8 = undefined;
            const n = try decompress.reader.readSliceShort(&extra);
            if (n == 0) break;
            return error.StreamTooLong;
        }

        const room = max_size - buf.items.len;
        const want = @min(chunk_size, room);
        try buf.ensureUnusedCapacity(allocator, want);
        const dest = buf.unusedCapacitySlice()[0..want];
        const n = try decompress.reader.readSliceShort(dest);
        if (n == 0) break;
        crc.update(dest[0..n]);
        buf.items.len += n;
    }

    const meta = decompress.container_metadata.gzip;
    if (crc.final() != meta.crc) return error.WrongGzipChecksum;
    const truncated_size: u32 = @truncate(buf.items.len - member_start);
    if (truncated_size != meta.count) return error.WrongGzipSize;
}

/// A writer that buffers uncompressed output and writes gzip-compressed data on close.
pub const GzipWriter = struct {
    allocator: Allocator,
    path: []const u8,
    buffer: std.Io.Writer.Allocating,
    closed: bool = false,

    pub fn init(allocator: Allocator, path: []const u8) !GzipWriter {
        return .{
            .allocator = allocator,
            .path = path,
            .buffer = .init(allocator),
        };
    }

    pub fn writer(self: *GzipWriter) *std.Io.Writer {
        return &self.buffer.writer;
    }

    pub fn close(self: *GzipWriter) !void {
        if (self.closed) return;

        const data = try self.buffer.toOwnedSlice();
        self.closed = true;
        defer self.allocator.free(data);

        var threaded: std.Io.Threaded = .init_single_threaded;
        const io = threaded.io();
        var file = try std.Io.Dir.cwd().createFile(io, self.path, .{});
        defer file.close(io);

        var file_buf: [4096]u8 = undefined;
        var file_writer = file.writer(io, &file_buf);
        const flate_buf = try self.allocator.alloc(u8, flate.max_window_len);
        defer self.allocator.free(flate_buf);

        var compressor = try flate.Compress.init(
            &file_writer.interface,
            flate_buf,
            .gzip,
            .default,
        );
        try compressor.writer.writeAll(data);
        try compressor.finish();
        try file_writer.interface.flush();
    }

    pub fn deinit(self: *GzipWriter) void {
        if (!self.closed) self.buffer.deinit();
        self.* = undefined;
    }
};

test "readGzip decompresses gzip store block" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var tmp_dir = std.testing.tmpDir(.{});
    defer tmp_dir.cleanup();

    const gz_data = [_]u8{
        0x1f, 0x8b, 0x08, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x03,
        0x01, 0x0c, 0x00, 0xf3, 0xff, 'H',  'e',  'l',  'l',  'o',
        ' ',  'w',  'o',  'r',  'l',  'd',  '\n', 0xd5, 0xe0, 0x39,
        0xb7, 0x0c, 0x00, 0x00, 0x00,
    };
    try tmp_dir.dir.writeFile(io, .{ .sub_path = "test.gz", .data = &gz_data });

    const tmp_path = try tmp_dir.dir.realPathFileAlloc(io, "test.gz", allocator);
    defer allocator.free(tmp_path);

    const out = try readGzip(allocator, tmp_path);
    defer allocator.free(out);
    try std.testing.expectEqualStrings("Hello world\n", out);
}

test "readGzipLimit rejects decompressed data above limit" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var tmp_dir = std.testing.tmpDir(.{});
    defer tmp_dir.cleanup();

    const gz_data = [_]u8{
        0x1f, 0x8b, 0x08, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x03,
        0x01, 0x0c, 0x00, 0xf3, 0xff, 'H',  'e',  'l',  'l',  'o',
        ' ',  'w',  'o',  'r',  'l',  'd',  '\n', 0xd5, 0xe0, 0x39,
        0xb7, 0x0c, 0x00, 0x00, 0x00,
    };
    try tmp_dir.dir.writeFile(io, .{ .sub_path = "test.gz", .data = &gz_data });

    const tmp_path = try tmp_dir.dir.realPathFileAlloc(io, "test.gz", allocator);
    defer allocator.free(tmp_path);

    const result = readGzipLimit(allocator, tmp_path, 5);
    try std.testing.expectError(error.StreamTooLong, result);
}

test "readGzip rejects corrupted CRC and concatenates multi-member gzip" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var tmp_dir = std.testing.tmpDir(.{});
    defer tmp_dir.cleanup();

    const member1 = [_]u8{
        0x1f, 0x8b, 0x08, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x03,
        0x01, 0x0c, 0x00, 0xf3, 0xff, 'H',  'e',  'l',  'l',  'o',
        ' ',  'w',  'o',  'r',  'l',  'd',  '\n', 0xd5, 0xe0, 0x39,
        0xb7, 0x0c, 0x00, 0x00, 0x00,
    };

    var bad_crc = member1;
    bad_crc[bad_crc.len - 8] ^= 0xff;
    try tmp_dir.dir.writeFile(io, .{ .sub_path = "bad.gz", .data = &bad_crc });
    const bad_path = try tmp_dir.dir.realPathFileAlloc(io, "bad.gz", allocator);
    defer allocator.free(bad_path);
    try std.testing.expectError(error.WrongGzipChecksum, readGzip(allocator, bad_path));

    const multi = member1 ++ member1;
    try tmp_dir.dir.writeFile(io, .{ .sub_path = "multi.gz", .data = &multi });
    const multi_path = try tmp_dir.dir.realPathFileAlloc(io, "multi.gz", allocator);
    defer allocator.free(multi_path);
    const out = try readGzip(allocator, multi_path);
    defer allocator.free(out);
    try std.testing.expectEqualStrings("Hello world\nHello world\n", out);
}

test "readGzip reads non-gzip file transparently" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var tmp_dir = std.testing.tmpDir(.{});
    defer tmp_dir.cleanup();

    try tmp_dir.dir.writeFile(io, .{ .sub_path = "plain.gz", .data = "raw content" });
    const tmp_path = try tmp_dir.dir.realPathFileAlloc(io, "plain.gz", allocator);
    defer allocator.free(tmp_path);

    const out = try readGzip(allocator, tmp_path);
    defer allocator.free(out);
    try std.testing.expectEqualStrings("raw content", out);
}

test "readGzip empty file returns empty" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var tmp_dir = std.testing.tmpDir(.{});
    defer tmp_dir.cleanup();

    try tmp_dir.dir.writeFile(io, .{ .sub_path = "empty.gz", .data = "" });
    const tmp_path = try tmp_dir.dir.realPathFileAlloc(io, "empty.gz", allocator);
    defer allocator.free(tmp_path);

    const out = try readGzip(allocator, tmp_path);
    defer allocator.free(out);
    try std.testing.expectEqualStrings("", out);
}

test "GzipWriter writes gzip output" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var tmp_dir = std.testing.tmpDir(.{});
    defer tmp_dir.cleanup();

    const tmp_path = try tmp_dir.dir.realPathFileAlloc(io, ".", allocator);
    defer allocator.free(tmp_path);
    const out_path = try std.fmt.allocPrint(allocator, "{s}/out.gz", .{tmp_path});
    defer allocator.free(out_path);

    var gw = try GzipWriter.init(allocator, out_path);
    try gw.writer().writeAll("Hello, gzip writer!\nLine two.\n");
    try gw.close();
    gw.deinit();

    const out = try readGzip(allocator, out_path);
    defer allocator.free(out);
    try std.testing.expectEqualStrings("Hello, gzip writer!\nLine two.\n", out);
}
