#pragma once
#include "fast128.hpp"
#include <span>

namespace fast128 {
// Generator rows are unpacked. Row reduction also handles nonsystematic input.
template<int N>
class GeneratorDecoder {
    using D=ShortDecoder<N>;
    static constexpr int K=D::dimension;
public:
    using Matrix=std::span<const std::int8_t,N*K>;
    using Soft=std::span<const std::int8_t,N>;
    using Bytes=std::span<std::uint8_t,(N+7)/8>;
private:
    static typename D::Checks checks(Matrix matrix) {
        std::array<Word,K> g{};
        for(int i=0;i<K;++i)for(int j=0;j<N;++j) {
            int v=matrix[i*N+j];
            if(v!=0 && v!=1)throw std::invalid_argument("nonbinary generator");
            g[i]|=Word(v)<<j;
        }
        int rank=0;
        Word pivots=0;
        std::array<int,K> pivot{};
        for(int col=0;col<N && rank<K;++col) {
            Word mask=Word(1)<<col;
            int row=rank;
            while(row<K && !(g[row]&mask))++row;
            if(row==K)continue;
            std::swap(g[rank],g[row]);
            for(int i=0;i<K;++i)if(i!=rank && (g[i]&mask))g[i]^=g[rank];
            pivots|=mask;
            pivot[rank++]=col;
        }
        if(rank!=K)throw std::invalid_argument("dependent generator rows");
        typename D::Checks h{};
        int row=0;
        for(int j=0;j<N;++j)if(!(pivots&(Word(1)<<j))) {
            Word x=Word(1)<<j;
            for(int i=0;i<K;++i)x|=((g[i]>>j)&1)<<pivot[i];
            h[row++]=x;
        }
        return h;
    }
    const D decoder;
public:
    explicit GeneratorDecoder(Matrix matrix):decoder(checks(matrix)){}
    // Output bit i uses mask 0x80 >> (i%8). Unused low bits are zero.
    std::int64_t decode(Bytes out, Soft input, double scale) const {
        typename D::Input in{};
        std::copy(input.begin(),input.end(),in.begin());
        auto [word,cost]=decoder.decode(in,scale);
        std::fill(out.begin(),out.end(),0);
        for(int j=0;j<N;++j)out[j/8]|=std::uint8_t(((word>>j)&1)<<(7-j%8));
        return cost;
    }
};
}
