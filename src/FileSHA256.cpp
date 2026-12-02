#include "FileSHA256.hpp"

#include <array>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {
constexpr std::array<std::uint32_t, 64> k = {{
    0x428a2f98u,0x71374491u,0xb5c0fbcfu,0xe9b5dba5u,0x3956c25bu,0x59f111f1u,0x923f82a4u,0xab1c5ed5u,
    0xd807aa98u,0x12835b01u,0x243185beu,0x550c7dc3u,0x72be5d74u,0x80deb1feu,0x9bdc06a7u,0xc19bf174u,
    0xe49b69c1u,0xefbe4786u,0x0fc19dc6u,0x240ca1ccu,0x2de92c6fu,0x4a7484aau,0x5cb0a9dcu,0x76f988dau,
    0x983e5152u,0xa831c66du,0xb00327c8u,0xbf597fc7u,0xc6e00bf3u,0xd5a79147u,0x06ca6351u,0x14292967u,
    0x27b70a85u,0x2e1b2138u,0x4d2c6dfcu,0x53380d13u,0x650a7354u,0x766a0abbu,0x81c2c92eu,0x92722c85u,
    0xa2bfe8a1u,0xa81a664bu,0xc24b8b70u,0xc76c51a3u,0xd192e819u,0xd6990624u,0xf40e3585u,0x106aa070u,
    0x19a4c116u,0x1e376c08u,0x2748774cu,0x34b0bcb5u,0x391c0cb3u,0x4ed8aa4au,0x5b9cca4fu,0x682e6ff3u,
    0x748f82eeu,0x78a5636fu,0x84c87814u,0x8cc70208u,0x90befffau,0xa4506cebu,0xbef9a3f7u,0xc67178f2u
}};
inline std::uint32_t rot(std::uint32_t x, unsigned n) { return (x >> n) | (x << (32u - n)); }
class Sha256 {
public:
    void update(const unsigned char* p, std::size_t len) {
        for (std::size_t i = 0; i < len; ++i) {
            bytes_[filled_++] = p[i];
            if (filled_ == 64) { block(); filled_ = 0; }
            ++count_;
        }
    }
    std::string digest() {
        const std::uint64_t bits = count_ * 8u;
        const unsigned char marker = 0x80;
        update(&marker, 1);
        const unsigned char zero = 0;
        while (filled_ != 56) update(&zero, 1);
        unsigned char length[8]{};
        for (int i = 0; i < 8; ++i) length[7-i] = static_cast<unsigned char>(bits >> (8*i));
        update(length, 8);
        std::ostringstream output;
        output << std::hex << std::setfill('0');
        for (std::uint32_t h : h_) output << std::setw(8) << h;
        return output.str();
    }
private:
    void block() {
        std::uint32_t w[64]{};
        for (unsigned i = 0; i < 16; ++i) {
            const unsigned j = 4*i;
            w[i] = (std::uint32_t(bytes_[j]) << 24) | (std::uint32_t(bytes_[j+1]) << 16) |
                   (std::uint32_t(bytes_[j+2]) << 8) | std::uint32_t(bytes_[j+3]);
        }
        for (unsigned i = 16; i < 64; ++i) {
            const auto x = w[i-15], y = w[i-2];
            w[i] = w[i-16] + (rot(x,7)^rot(x,18)^(x>>3)) + w[i-7] +
                   (rot(y,17)^rot(y,19)^(y>>10));
        }
        auto a=h_[0], b=h_[1], c=h_[2], d=h_[3], e=h_[4], f=h_[5], g=h_[6], h=h_[7];
        for (unsigned i = 0; i < 64; ++i) {
            const auto s1=rot(e,6)^rot(e,11)^rot(e,25);
            const auto choose=(e&f)^(~e&g);
            const auto t1=h+s1+choose+k[i]+w[i];
            const auto s0=rot(a,2)^rot(a,13)^rot(a,22);
            const auto majority=(a&b)^(a&c)^(b&c);
            const auto t2=s0+majority;
            h=g; g=f; f=e; e=d+t1; d=c; c=b; b=a; a=t1+t2;
        }
        h_[0]+=a;h_[1]+=b;h_[2]+=c;h_[3]+=d;h_[4]+=e;h_[5]+=f;h_[6]+=g;h_[7]+=h;
    }
    std::array<unsigned char,64> bytes_{};
    std::array<std::uint32_t,8> h_{{0x6a09e667u,0xbb67ae85u,0x3c6ef372u,0xa54ff53au,
                                     0x510e527fu,0x9b05688cu,0x1f83d9abu,0x5be0cd19u}};
    std::uint64_t count_=0;
    std::size_t filled_=0;
};
} // namespace

std::string sha256File(const std::string& path) {
    std::ifstream input(path, std::ios::binary);
    if (!input) throw std::runtime_error("Cannot open seismic source for SHA-256: " + path);
    Sha256 hash;
    std::array<char,16384> buffer{};
    while (input) {
        input.read(buffer.data(), static_cast<std::streamsize>(buffer.size()));
        const auto n = input.gcount();
        if (n > 0) hash.update(reinterpret_cast<const unsigned char*>(buffer.data()),
                               static_cast<std::size_t>(n));
    }
    if (input.bad()) throw std::runtime_error("Error hashing seismic source: " + path);
    return hash.digest();
}