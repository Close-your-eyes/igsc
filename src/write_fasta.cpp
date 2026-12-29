#include <Rcpp.h>
#include <R_ext/Memory.h>
#include <algorithm>
#include <cstring>

namespace {

// Reuse one buffer instead of creating an R string for each FASTA line.
// R's binary connections handle files, compression and platform-specific paths.
class FastaBuffer {
    Rcpp::RawVector buffer;
    Rcpp::RObject connection;
    Rcpp::Function write_bin;
    std::size_t used;

    void flush_full() {
        write_bin(buffer, connection);
        used = 0;
        Rcpp::checkUserInterrupt();
    }

public:
    explicit FastaBuffer(SEXP con)
        : buffer(1024 * 1024), connection(con),
          write_bin(Rcpp::Environment::base_env()["writeBin"]), used(0) {}

    void append(const char* data, std::size_t n) {
        while (n > 0) {
            const std::size_t space = static_cast<std::size_t>(buffer.size()) - used;
            const std::size_t take = std::min(n, space);
            std::memcpy(buffer.begin() + used, data, take);
            used += take;
            data += take;
            n -= take;
            if (used == static_cast<std::size_t>(buffer.size())) {
                flush_full();
            }
        }
    }

    void put(char c) {
        buffer[used++] = static_cast<Rbyte>(c);
        if (used == static_cast<std::size_t>(buffer.size())) {
            flush_full();
        }
    }

    void finish() {
        if (used > 0) {
            Rcpp::RawVector tail(used);
            std::memcpy(tail.begin(), buffer.begin(), used);
            write_bin(tail, connection);
            used = 0;
        }
    }
};

// For ordinary DNA/protein strings, all characters are single-byte ASCII.
// UTF-8 sequences are also supported, without splitting multibyte characters.
bool validate_sequence(const char* data, std::size_t n, R_xlen_t index) {
    unsigned char flags = 0;
    for (std::size_t j = 0; j < n; ++j) {
        const unsigned char c = static_cast<unsigned char>(data[j]);
        if (c == '\n' || c == '\r') {
            Rcpp::stop("Sequence %lld contains a line break.",
                       static_cast<long long>(index + 1));
        }
        flags |= c;
    }
    return (flags & 0x80) == 0;
}

void write_sequence(FastaBuffer& out, const char* data, std::size_t n,
                    std::size_t width, bool ascii) {
    if (ascii) {
        for (std::size_t pos = 0; pos < n;) {
            const std::size_t take = std::min(width, n - pos);
            out.append(data + pos, take);
            out.put('\n');
            pos += take;
        }
        return;
    }

    // Rf_translateCharUTF8 supplies UTF-8; count leading bytes as characters.
    std::size_t pos = 0;
    while (pos < n) {
        const std::size_t start = pos;
        std::size_t count = 0;
        while (pos < n) {
            const unsigned char c = static_cast<unsigned char>(data[pos]);
            if ((c & 0xC0) != 0x80) {
                if (count == width) break;
                ++count;
            }
            ++pos;
        }
        out.append(data + start, pos - start);
        out.put('\n');
    }
}

} // namespace

// Internal writer. R owns and closes the binary output connection.
// [[Rcpp::export]]
void write_fasta_cpp(Rcpp::CharacterVector seqs,
                     Rcpp::CharacterVector headers,
                     SEXP connection, int linewidth) {
    if (linewidth < 1) Rcpp::stop("linewidth must be positive.");
    if (headers.size() != seqs.size()) Rcpp::stop("One header per sequence is required.");

    FastaBuffer out(connection);
    const std::size_t width = static_cast<std::size_t>(linewidth);

    for (R_xlen_t i = 0; i < seqs.size(); ++i) {
        if (i % 1024 == 0) Rcpp::checkUserInterrupt();

        SEXP header = STRING_ELT(headers, i);
        SEXP seq = STRING_ELT(seqs, i);
        if (header == NA_STRING || seq == NA_STRING) {
            Rcpp::stop("Missing header or sequence at record %lld.",
                       static_cast<long long>(i + 1));
        }

        // Release temporary encoding conversions after each record.
        void* mark = vmaxget();
        const char* id = Rf_translateCharUTF8(header);
        const std::size_t id_len = std::strlen(id);
        if (std::memchr(id, '\r', id_len) || std::memchr(id, '\n', id_len)) {
            Rcpp::stop("Header %lld contains a line break.",
                       static_cast<long long>(i + 1));
        }
        const char* data = Rf_translateCharUTF8(seq);
        const std::size_t n = std::strlen(data);
        const bool ascii = validate_sequence(data, n, i);

        out.put('>');
        out.append(id, id_len);
        out.put('\n');
        write_sequence(out, data, n, width, ascii);
        vmaxset(mark);
    }
    out.finish();
}
