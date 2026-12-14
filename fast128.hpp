#include <functional>
#include <cstdlib>
// Soft decoding for binary [128,64], [127,64] and [120,60] codes.
// Made by SLIME. C++20 with 128-bit unsigned integers. Optional BMI2.
#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#if defined(__BMI2__) && defined(__x86_64__)
#include <immintrin.h>
#endif
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

namespace fast128 { inline thread_local bool g_crc=false; inline thread_local __uint128_t g_hard=0; inline thread_local __uint128_t g_truth=0; inline thread_local int g_order=-1; inline bool (*g_crcfn)(__uint128_t)=nullptr; }
namespace fast128 {
using Word = __uint128_t;
using Checks = std::array<Word,64>;
using Input = std::array<std::int8_t,128>;
namespace detail {
using Syndrome = uint64_t;
using Cost = int64_t;
constexpr int max_bits = 128;

inline Word bit(int i) { return Word{1} << i; }
inline int first(Word x) {
    uint64_t low = x;
    return low ? __builtin_ctzll(low) : 64 + __builtin_ctzll(x >> 64);
}
inline int count(Word x) { return __builtin_popcountll(x) + __builtin_popcountll(x >> 64); }
inline int parity(Word x) { return count(x) & 1; }

struct Code {
    int n;
    Word all;
    std::vector<Word> checks;
    std::array<Syndrome, max_bits> column{};

    Code(int n_, const std::vector<Word>& rows) : n(n_), all(~Word{0} >> (128 - n_)), checks(rows) {
        for (size_t j = 0; j < checks.size(); ++j) {
            if (!checks[j] || (checks[j] & ~all)) throw std::runtime_error("invalid parity row");
            for (Word x = checks[j]; x; x &= x - 1) column[first(x)] |= Syndrome{1} << j;
        }
    }

    Syndrome syndrome(Word x) const {
        Syndrome out = 0;

        for (; x; x &= x - 1) out ^= column[first(x)];
        return out;
    }
};

struct Frame {
    std::array<Cost, max_bits> weight{};
    std::vector<int> order;
    Word hard = 0;
    Syndrome target;

    Frame(const Code& code, const Input& llr, bool sort = true) : order(sort ? code.n : 0) {
        for (int i = 0; i < code.n; ++i) {
            if (llr[i] < 0) { hard |= bit(i);  }
            weight[i] = std::abs(Cost{llr[i]});
        }
        target = code.syndrome(hard);
        if (!sort) return;
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin(), order.end(), [&](int a, int b) {  return weight[a] < weight[b]; });
    }

    Cost cost(Word x) const {
        Cost out = 0;

        for (; x; x &= x - 1) out += weight[first(x)];
        return out;
    }
};

struct Basis {
    std::array<Syndrome, 64> image{};
    std::array<Word, 64> preimage{};
    std::vector<int> free_bits;
    std::vector<Word> moves;

    Basis() = default;

    Basis(const Code& code, const Frame& frame) {
        for (int i : frame.order) {
            Syndrome s = code.column[i];
            Word x = bit(i);
            while (s) {
                int p = 63 - __builtin_clzll(s);
                if (!image[p]) {
                    image[p] = s;
                    preimage[p] = x;
                    break;
                }

                s ^= image[p];
                x ^= preimage[p];
            }
            if (!s) {
                free_bits.push_back(i);
                moves.push_back(x);
            }
        }
    }

    Word solve(Syndrome s) const {
        Word x = 0;
        while (s) {
            int p = 63 - __builtin_clzll(s);
            if (!image[p]) throw std::runtime_error("inconsistent syndrome");

            s ^= image[p];
            x ^= preimage[p];
        }
        return x;
    }
};


struct Answer {
    Word correction;
    Cost value;
    uint64_t work = 0;
    bool certified = false;
    bool osd2_complete = false;

    void consider(Word x, Cost v) {
        if(fast128::g_crc && !fast128::g_crcfn(fast128::g_hard^x)) return;

        if (v < value) {
            value = v;
            correction = x;
        }
    }
};

// A completed block has a fixed map from its leading syndrome bits to
// the XOR of the scalar pivot pairs which cancels those bits.
template<unsigned Width>
class SyndromeBlocks {
    static_assert(Width >= 2 && Width <= 4);
    static constexpr unsigned entries = 1u << Width;
    static constexpr unsigned mask = entries - 1;
    struct Table {
        std::array<Syndrome, entries> image;
        std::array<Word, entries> preimage;
    };
    std::array<Table, 64 / Width> tables;
    uint64_t installed = 0;
    uint64_t ready = 0;

public:
    void install(unsigned pivot, const Basis& basis) {
        const unsigned block = pivot / Width;
        if (block == tables.size()) return;
        const unsigned base = block * Width;
        installed |= uint64_t{1} << pivot;
        if (((installed >> base) & mask) != mask) return;

        auto& table = tables[block];
        table.image[0] = 0;
        table.preimage[0] = 0;
        for (unsigned offset = 0; offset < Width; ++offset) {
            const unsigned high = 1u << offset;
            const Syndrome row = basis.image[base + offset];
            const unsigned lower_key = (row >> base) & (high - 1);
            const Syndrome image = row ^ table.image[lower_key];
            const Word preimage = basis.preimage[base + offset] ^ table.preimage[lower_key];
            for (unsigned key = 0; key < high; ++key) {
                table.image[high | key] = table.image[key] ^ image;
                table.preimage[high | key] = table.preimage[key] ^ preimage;
            }
        }
        ready |= uint64_t{1} << block;
    }

    bool reduce(unsigned pivot, Syndrome& image, Word& preimage) const {
        const unsigned block = pivot / Width;
        if (!((ready >> block) & 1u)) return false;
        const auto& table = tables[block];
        const unsigned key = (image >> (block * Width)) & mask;
        image ^= table.image[key];
        preimage ^= table.preimage[key];
        return true;
    }

    bool complete(unsigned syndrome_width) const {
        return syndrome_width % Width == 0 &&
               ready == (uint64_t{1} << (syndrome_width / Width)) - 1;
    }

    void sweep(unsigned syndrome_width, Syndrome& image, Word& preimage) const {
        for (unsigned block = syndrome_width / Width; block-- > 0;) {
            const unsigned key = (image >> (block * Width)) & mask;
            const auto& table = tables[block];
            image ^= table.image[key];
            preimage ^= table.preimage[key];
        }
    }

    Word solve(Syndrome syndrome, const Basis& basis) const {
        Word correction = 0;
        while (syndrome) {
            const unsigned pivot = 63 - __builtin_clzll(syndrome);
            if (reduce(pivot, syndrome, correction)) continue;
            if (!basis.image[pivot]) throw std::runtime_error("inconsistent syndrome");
            syndrome ^= basis.image[pivot];
            correction ^= basis.preimage[pivot];
        }
        return correction;
    }
};

template<unsigned Width, bool sweep = false>
Basis make_block_basis(const Code& code, const Frame& frame, Word* audit_solve = nullptr) {
    Basis basis;
    SyndromeBlocks<Width> blocks;
    const unsigned syndrome_width = code.checks.size();
    bool complete = false;
    for (int coordinate : frame.order) {
        Syndrome image = code.column[coordinate];
        Word preimage = bit(coordinate);
        if constexpr (sweep) {
            if (complete) blocks.sweep(syndrome_width, image, preimage);
        }
        while (image) {
            const unsigned pivot = 63 - __builtin_clzll(image);
            if (blocks.reduce(pivot, image, preimage)) continue;
            if (!basis.image[pivot]) {
                basis.image[pivot] = image;
                basis.preimage[pivot] = preimage;
                blocks.install(pivot, basis);
                if constexpr (sweep) complete = blocks.complete(syndrome_width);
                break;
            }
            image ^= basis.image[pivot];
            preimage ^= basis.preimage[pivot];
        }
        if (!image) {
            basis.free_bits.push_back(coordinate);
            basis.moves.push_back(preimage);
        }
    }
    if (audit_solve) *audit_solve = blocks.solve(frame.target, basis);
    return basis;
}
class CostTable {
    std::array<std::array<Cost, 16>, max_bits / 4> subset_costs{};

public:
    CostTable(const Frame& frame, int n) {

        for (int i = 0; i < (n + 3) / 4; ++i) {
            for (unsigned subset = 1; subset < 16; ++subset) {
                unsigned bit_index = __builtin_ctz(subset);
                subset_costs[i][subset] =
                    subset_costs[i][subset & (subset - 1)] + frame.weight[4 * i + bit_index];
            }
        }
    }

    Cost operator()(Word correction) const {
        Cost cost = 0;
        for (size_t block = 0; correction; ++block, correction >>= 4) {
            cost += subset_costs[block][static_cast<unsigned>(correction) & 15];
        }
        return cost;
    }
    template<size_t offset, size_t... i>
    Cost half(uint64_t correction, std::index_sequence<i...>) const {
        return (subset_costs[offset + i][(correction >> (4 * i)) & 15] + ...);
    }

    Cost dense(Word correction) const {

        return half<0>(correction, std::make_index_sequence<16>{}) +
               half<16>(correction >> 64, std::make_index_sequence<16>{});
    }

};

constexpr unsigned half_width = 5;
constexpr unsigned half_size = 1u << half_width;
constexpr unsigned half_mask = half_size - 1;

struct Projection {
    Word positions = 0;
    std::array<unsigned, max_bits> signatures{};
    std::array<Cost, max_bits> paid{};
    unsigned target = 0;

    static unsigned compress(Word word, Word positions) {
        unsigned mask = 0;
        for (unsigned index = 0; positions; positions &= positions - 1, ++index) {
            mask |= unsigned(bool(word & (positions & -positions))) << index;
        }
        return mask;
    }

    static Word free_positions(const Basis& basis) {
        Word free = 0;
        for (int coordinate : basis.free_bits) free |= bit(coordinate);
        return free;
    }

    Projection(const Frame& frame, const Basis& basis, Word center)
        : Projection(frame, basis, center, free_positions(basis)) {}

    Projection(const Frame& frame, const Basis& basis, Word center, Word free, bool cache_masks = false) {
        unsigned size = 0;
        for (auto it = frame.order.rbegin(); it != frame.order.rend(); ++it) {
            if (free & bit(*it)) continue;
            positions |= bit(*it);
            if (++size == 2 * half_width) break;
        }
        if (cache_masks) {
            std::array<Word, 2 * half_width> masks;
            Word remaining = positions;
            for (unsigned index = size; index > 0; --index) {
                masks[index - 1] = remaining & -remaining;
                remaining &= remaining - 1;
            }
            const auto pack = [&](Word word) {
                unsigned key = 0;
                for (unsigned index = 0; index < size; ++index) {
                    key = (key << 1) | bool(word & masks[index]);
                }
                return key;
            };
            target = pack(center);
            for (size_t rank = 0; rank < basis.moves.size(); ++rank) {
                signatures[rank] = pack(basis.moves[rank]);
            }
        } else {
            target = compress(center, positions);
            for (size_t rank = 0; rank < basis.moves.size(); ++rank) {
                signatures[rank] = compress(basis.moves[rank], positions);
            }
        }
        for (size_t rank = 0; rank < basis.moves.size(); ++rank) {
            paid[rank] = frame.weight[basis.free_bits[rank]];
        }
    }
};

template<class Mask = Word>
struct SoftHalf {
    std::array<Mask, half_size> exact{};
    std::array<Mask, half_size> one{};
    std::array<Mask, half_size> soft_one{};
    std::array<Mask, half_size> soft_two{};

    void expand_full() {
        static_assert(half_width == 5);
        const auto union_with_neighbours = [](const auto& table, unsigned key) {
            return table[key] | table[key ^ 1] | table[key ^ 2] | table[key ^ 4]
                | table[key ^ 8] | table[key ^ 16];
        };
        Mask ranks = 0;
        for (unsigned key = 0; key < half_size; ++key) {
            ranks |= exact[key];
            one[key] = union_with_neighbours(exact, key);
        }
        for (unsigned key = 0; key < half_size / 2; ++key) {
            const Mask within_two = union_with_neighbours(one, key);
            soft_two[key] = within_two;
            // Each rank is within two of exactly one of these two keys.
            soft_two[key ^ half_mask] = ranks ^ within_two;
        }
    }

    static Mask permitted_full(const SoftHalf& low, const SoftHalf& high, unsigned residual) {
        const unsigned lo = residual & half_mask;
        const unsigned hi = residual >> half_width;
        return (low.exact[lo] & high.soft_two[hi])
             | (low.soft_two[lo] & high.exact[hi])
             | (low.one[lo] & high.one[hi]);
    }

};
inline uint64_t extract_bits(uint64_t value, uint64_t mask) {
#if defined(__BMI2__) && defined(__x86_64__)
    return _pext_u64(value,mask);
#else
    uint64_t result=0;
    for (uint64_t output=1; mask; mask &= mask-1, output <<= 1) {
        if (value & (mask & -mask)) result |= output;
    }
    return result;
#endif
}

// Encode the pivot part of every move once. Floor costs on pivots only.
// For a known list of free flips paid is exact, with no free bits in center.
struct PackedPivots {
    uint64_t move[64], origin, masks[5]{};
    Cost step;
    PackedPivots(const Frame& frame,const Basis& basis,Word center,Word free,int n) {
        const Word pivots=(~free)&(~Word{0}>>(128-n));
        if(count(pivots)>64 || basis.moves.size()>64 || (center&free)) throw std::logic_error("basis");
        unsigned shift=__builtin_popcountll((uint64_t)pivots);
        auto pack=[&](Word x) {
            uint64_t lo=extract_bits(x,pivots);
            return shift==64 ? lo : lo|(extract_bits(x>>64,pivots>>64)<<shift);
        };
        origin=pack(center);
        for(size_t i=0;i<basis.moves.size();++i) move[i]=pack(basis.moves[i]);
        Cost maxw=0;
        for(Word v=pivots;v;v&=v-1) maxw=std::max(maxw,frame.weight[first(v)]);
        step=std::max(Cost{1},(maxw+30)/31);
        uint64_t bitmask=1;
        for(Word v=pivots;v;v&=v-1,bitmask<<=1){
            unsigned w=frame.weight[first(v)]/step;
            for(unsigned b=0;b<5;++b) masks[b]|=bitmask & (uint64_t(0)-((w>>b)&1u));
        }
    }
    inline Cost bound(uint64_t v,Cost paid) const {
        return paid+step*(__builtin_popcountll(v&masks[0])+2*__builtin_popcountll(v&masks[1])+
            4*__builtin_popcountll(v&masks[2])+8*__builtin_popcountll(v&masks[3])+
            16*__builtin_popcountll(v&masks[4]));
    }
};
template<bool generous>
void window(const Basis& basis,Word center,const CostTable& scorer,const PackedPivots& piv,
            Answer& best,const Projection& projection) {
    constexpr int A=generous?16:12,B=generous?32:24,C=generous?42:36,D=generous?60:52;
    constexpr int C1=generous?32:24,D1=generous?48:36;
    const auto& sig=projection.signatures;
    const auto& w=projection.paid;
    struct Entry {uint16_t prev;uint8_t a,b;};
    Entry pairs[1+A*B];uint16_t head[1024]{};
    constexpr auto near=[](){
        std::array<uint32_t,32> a{};
        for(int x=0;x<32;x++)for(int b=1;b<32;b*=2)a[x]|=1u<<(x^b);
        return a;
    }();
    uint32_t rows[32]{},cols[32]{};
    int n=0;
    for(int c=2;c<C;c++){

        int b=c-1;
        if(b<B)for(int a=0;a<std::min(A,b);a++){
            unsigned t=sig[a]^sig[b];
            pairs[++n]={head[t],uint8_t(a),uint8_t(b)};
            head[t]=n;
            rows[t>>5]|=1u<<(t&31);
            cols[t&31]|=1u<<(t>>5);
        }
        unsigned key=projection.target^sig[c];
        uint64_t tail=piv.origin^piv.move[c];
        for(int d=c+1;d<D;d++){
            unsigned t=key^sig[d];
            auto visit=[&](unsigned u){
                for(int j=head[u];j;j=pairs[j].prev){
                    int a=pairs[j].a,b=pairs[j].b;

                    if(piv.bound(tail^piv.move[d]^piv.move[a]^piv.move[b],w[a]+w[b]+w[c]+w[d])>=best.value) continue;
                    Word x=center^basis.moves[a]^basis.moves[b]^basis.moves[c]^basis.moves[d];
                    ++best.work;
                    best.consider(x,scorer.dense(x));
                }
            };
            visit(t);
            if(c<C1 && d<D1){
                unsigned hi=t>>5,lo=t&31;
                for(uint32_t m=rows[hi]&near[lo];m;m&=m-1)visit((hi<<5)|__builtin_ctz(m));
                for(uint32_t m=cols[lo]&near[hi];m;m&=m-1)visit((__builtin_ctz(m)<<5)|lo);
            }
        }
    }

}

inline void packed_radius(const Frame& frame, const Basis& basis, Word center,
                             const CostTable& scorer, const PackedPivots& piv,
                             Answer& best, const Projection& projection) {
    const auto& paid = projection.paid;
    const auto& signatures = projection.signatures;
    const auto& moves = basis.moves;
    using Mask = uint64_t;
    SoftHalf<Mask> low, high;
    for (unsigned rank = 0; rank < moves.size(); ++rank) {
        const Mask flag = Mask{1} << rank;
        low.exact[signatures[rank] & half_mask] |= flag;
        high.exact[signatures[rank] >> half_width] |= flag;
    }
    constexpr unsigned signature_count = 1u << (2 * half_width);

    std::array<Cost, signature_count> projected_cost;
    {
        projected_cost[0] = 0;
        Word positions = projection.positions;
        for (unsigned index = 0; positions; positions &= positions - 1, ++index) {
            const unsigned singleton = 1u << index;
            projected_cost[singleton] = frame.weight[first(positions)];
            for (unsigned other = 1; other < singleton; other <<= 1) {
                projected_cost[singleton | other] = projected_cost[singleton] + projected_cost[other];
            }
        }
    }
    low.expand_full();
    high.expand_full();
    for (unsigned i = 0; i + 2 < moves.size(); ++i) {
        if (paid[i] + paid[i + 1] + paid[i + 2] >= best.value) break;

        const Word single = center ^ moves[i];
        const unsigned needed = projection.target ^ signatures[i];
        for (unsigned j = i + 1; j + 1 < moves.size(); ++j) {
            const Cost partial = paid[i] + paid[j];
            if (partial + paid[j + 1] >= best.value) break;
            const unsigned residual = needed ^ signatures[j];
            Mask thirds = SoftHalf<Mask>::permitted_full(low, high, residual);
            thirds &= ~((Mask{1} << (j + 1)) - 1);
            const uint64_t sig=piv.origin^piv.move[i]^piv.move[j];
            for (; thirds; thirds &= thirds - 1) {
                const int rank = std::countr_zero(thirds);
                if (partial + paid[rank] >= best.value) break;
                {
                    const unsigned mismatch = residual ^ signatures[rank];
                    if (partial + paid[rank] + projected_cost[mismatch] >= best.value) continue;
                }
                if(piv.bound(sig^piv.move[rank],partial+paid[rank])>=best.value) continue;
                const Word correction = single ^ moves[j] ^ moves[rank];
                ++best.work;
                best.consider(correction, scorer.dense(correction));
            }
        }
    }
}

template<int n=128>
inline Answer search(const Frame& frame, const Basis& basis, double scale) {
    const Word center = basis.solve(frame.target);
    Answer best{center, frame.cost(center)};
    if(fast128::g_crc && !fast128::g_crcfn(frame.hard^center)) best.value=INT64_MAX/4;
    Word free_mask = 0;
    for (int i : basis.free_bits) { free_mask |= bit(i);  }
    double expected_pivot_cost = 0;
    for (int i = 0; i < n; ++i) {

        if (!(free_mask & bit(i))) {
            const double w = frame.weight[i];
            expected_pivot_cost += w / (1 + std::exp(scale * w));

        }
    }
    static const double SL=getenv("SL")?atof(getenv("SL")):1.0;
    expected_pivot_cost*=SL;
    fast128::g_order=__builtin_popcountll((uint64_t)((fast128::g_hard^fast128::g_truth)&free_mask))+__builtin_popcountll((uint64_t)(((fast128::g_hard^fast128::g_truth)&free_mask)>>64));
    const int k = basis.moves.size();
    Cost minimum_free_cost = 0;

    if (!k || (!best.value&&!fast128::g_crc) || best.value < expected_pivot_cost + frame.weight[basis.free_bits[0]]) return best;
    const CostTable cost(frame, n);
    const PackedPivots piv(frame,basis,center,free_mask,n);
    for (int order = 1; order <= std::min(3, k); ++order) {
        minimum_free_cost += frame.weight[basis.free_bits[order - 1]];

        if (best.value < expected_pivot_cost + minimum_free_cost) break;

        if (order == 3) {
            const Projection projection(frame,basis,center,free_mask,true);
            packed_radius(frame,basis,center,cost,piv,best,projection);
            if(best.value>=expected_pivot_cost+minimum_free_cost+frame.weight[basis.free_bits[3]])
                window<true>(basis,center,cost,piv,best,projection);
            break;
        }
        for (int i = 0; i <= k - order; ++i) {
            const Cost weight = frame.weight[basis.free_bits[i]];

            if (weight >= best.value) break;

            const Word correction = center ^ basis.moves[i];

            const uint64_t sig=piv.origin^piv.move[i];
            if (order==1) {
                if(piv.bound(sig,weight)<best.value) {
                    ++best.work;
                    best.consider(correction,cost.dense(correction));
                }
            } else {
                for(int j=i+1;j<k;++j) {

                    const Cost paid=weight+frame.weight[basis.free_bits[j]];
                    if(paid>=best.value) break;
                    if(piv.bound(sig^piv.move[j],paid)>=best.value) continue;
                    const Word x=correction^basis.moves[j];
                    ++best.work;
                    best.consider(x,cost.dense(x));
                }
            }
        }
        if(order==2) best.osd2_complete=true;
    }
    if(fast128::g_crc && getenv("DEEP")){
        const int maxd=atoi(getenv("DEEP"));
        long budget=getenv("BUDGET")?atol(getenv("BUDGET")):300000;
        long nodes=getenv("NODES")?atol(getenv("NODES")):1L<<60;
        std::function<void(int,int,Word,uint64_t,Cost)> rec=[&](int start,int depth,Word x,uint64_t sig,Cost paid){
            if(depth>=4){ if(piv.bound(sig,paid)<best.value){ if(budget-->0){++best.work;best.consider(x,cost.dense(x));} } }
            if(depth>=maxd||budget<=0||--nodes<=0) return;
            for(int j=start;j<k;++j){
                Cost p=paid+frame.weight[basis.free_bits[j]];
                if(p>=best.value) break;
                rec(j+1,depth+1,x^basis.moves[j],sig^piv.move[j],p);
                if(budget<=0) return;
            }
        };
        rec(0,0,center,piv.origin,0);
    }
    return best;
}

} // namespace detail

template<int N>
class ShortDecoder {
    static_assert(N==120 || N==127 || N==128);
public:
    static constexpr int length=N, dimension=N-N/2;
    using Checks=std::array<Word,N/2>;
    using Input=std::array<std::int8_t,N>;
private:
    const detail::Code code;
public:
    explicit ShortDecoder(const Checks& rows) : code(N,{rows.begin(),rows.end()}) {
        detail::Frame zero(code,fast128::Input{});
        if(detail::Basis(code,zero).moves.size()!=dimension)
            throw std::invalid_argument("dependent check rows");
    }
    // Bit i is observation i. Positive favors zero. scale converts inputs
    // to natural-log likelihood ratios. The returned cost is unscaled.
    std::pair<Word,int64_t> decode(const Input& input,double scale) const {
        if(!(scale>0 && std::isfinite(scale))) throw std::invalid_argument("invalid scale");
        fast128::Input padded{};
        std::copy(input.begin(),input.end(),padded.begin());
        detail::Frame frame(code,padded);
        fast128::g_hard=frame.hard;
        if(!frame.target && !g_crc) return {frame.hard,0};
        auto basis=detail::make_block_basis<4,true>(code,frame);
        auto answer=detail::search<N>(frame,basis,scale);
        return {frame.hard^answer.correction,answer.value};
    }
};
using Decoder=ShortDecoder<128>;
} // namespace fast128
