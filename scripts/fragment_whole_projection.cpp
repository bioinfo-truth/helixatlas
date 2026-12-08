// Project observed, ordered PE150 paths. All biological evidence remains in WholeIndex.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

using Port = uint16_t;
using Arm = std::array<Port, 3>;
using Views = std::array<std::array<Arm, 2>, 2>;
constexpr uint32_t width = 1024, area = width * width;
constexpr unsigned k = 15;
constexpr uint32_t mask = (1u << (2*k)) - 1;
using Pixel = std::array<uint32_t, 2>;  // sequence groups and physical fragments
static_assert(sizeof(Views) == 24 && sizeof(Pixel) == 8);

uint32_t mix(uint32_t word) {
    word ^= word >> 16;
    word *= 0x7feb352du;
    word ^= word >> 15;
    word *= 0x846ca68bu;
    return word ^ (word >> 16);
}

void project_arm(const uint8_t* raw, Views& views, unsigned mate) {
    // Each 50 bp band contributes an oriented canonical 15-mer per view.
    // Reversing an arm reverses band order and flips the strand bit.
    auto at = [raw](unsigned pos) { return (raw[pos/4] >> (6-2*(pos%4))) & 3u; };
    bool flipped=false;
    for (unsigned pos=0;pos<150;++pos) {
        auto a=at(pos), b=3-at(149-pos);
        if (a!=b) {flipped=b<a;break;}
    }
    for (unsigned band=0; band<3; ++band) {
        uint32_t forward=0, reverse=0;
        std::array<uint32_t,2> best = {UINT32_MAX,UINT32_MAX};
        for (unsigned i=0; i<50; ++i) {
            unsigned pos=50*band+i;
            unsigned base=flipped ? 3-at(149-pos) : at(pos);
            forward=((forward<<2) | base) & mask;
            reverse=(reverse>>2) | ((3-base) << (2*(k-1)));
            if (i+1<k) continue;
            auto word=std::min(forward, reverse);
            std::array<uint32_t,2> ranks={mix(word),mix(word^0x9e3779b9u)};
            for (unsigned v=0;v<2;++v) {
                if (i+1==k || ranks[v]<best[v]) {
                    best[v]=ranks[v];
                    auto port=static_cast<Port>(((ranks[v] & 511u)<<1) | (forward>reverse));
                    views[v][mate][flipped ? 2-band : band]=port ^ flipped;
                }
            }
        }
    }
}

uint32_t edge(Port from, Port to) {return width*from + to;}

uint32_t tile(const Views& views, unsigned mate) {
    uint32_t word = edge(views[0][mate][1],views[1][mate][1]);
    return std::min(word,word^(width+1));
}

template<size_t N>
void accumulate(std::array<uint32_t,N> cells, Pixel* plane, uint32_t members) {
    std::sort(cells.begin(),cells.end());
    auto end=std::unique(cells.begin(),cells.end());
    for (auto it=cells.begin();it!=end;++it) {
        auto& pixel=plane[*it];
        if (UINT32_MAX-pixel[1]<members) throw std::overflow_error("pixel coverage");
        ++pixel[0];
        pixel[1]+=members;
    }
}

void paint(const Views& views, std::vector<Pixel>& planes,uint32_t members) {
    for (unsigned v=0;v<2;++v) {
        auto& a=views[v][0]; auto& b=views[v][1];
        std::array<uint32_t,8> trajectory;
        for (unsigned mate=0;mate<2;++mate) {
            auto& t=views[v][mate];
            trajectory[4*mate]=edge(t[0],t[1]);
            trajectory[4*mate+1]=edge(t[1],t[2]);
            trajectory[4*mate+2]=edge(t[2]^1,t[1]^1);
            trajectory[4*mate+3]=edge(t[1]^1,t[0]^1);
        }
        accumulate(trajectory,&planes[2*v*area],members);
        accumulate(std::array<uint32_t,2>{edge(a[1],b[1]^1),edge(b[1],a[1]^1)},
                   &planes[(2*v+1)*area],members);
    }
}

int main(int argc,char** argv) {
    try {
        if(argc!=8) throw std::runtime_error("sequences offsets ports planes landmarks tile-offsets tile-members required");
        std::ifstream sequences(argv[1],std::ios::binary), offsets(argv[2],std::ios::binary);
        std::ofstream ports(argv[3],std::ios::binary), grid(argv[4],std::ios::binary);
        std::ofstream landmarks(argv[5],std::ios::binary);
        ports.exceptions(std::ios::badbit|std::ios::failbit);
        grid.exceptions(std::ios::badbit|std::ios::failbit);
        landmarks.exceptions(std::ios::badbit|std::ios::failbit);
        uint32_t cursor=0,next=0;
        if(!offsets.read(reinterpret_cast<char*>(&cursor),4)||cursor) throw std::runtime_error("invalid first offset");
        std::array<uint8_t,76> raw;
        std::vector<Pixel> planes(4*area);
        std::vector<uint32_t> counts(area,0);
        uint64_t groups=0;
        while(sequences.read(reinterpret_cast<char*>(raw.data()),raw.size())) {
            if(!offsets.read(reinterpret_cast<char*>(&next),4)||next<=cursor) throw std::runtime_error("invalid group offsets");
            Views views{};
            project_arm(raw.data(),views,0);
            project_arm(raw.data()+38,views,1);
            if (++groups>UINT32_MAX/2) throw std::overflow_error("tile posting capacity");
            for(unsigned mate=0;mate<2;++mate) ++counts[tile(views,mate)];
            paint(views,planes,next-cursor);
            ports.write(reinterpret_cast<const char*>(&views),sizeof(views));
            // Retain one address, not a copied 38-mer. Lexical order of ACGT
            // is the unsigned order of the fixed-length packed sequence.
            using Word = unsigned __int128;
            Word best = ~Word(0);
            constexpr Word word_mask = (Word(1)<<76)-1;
            uint16_t location = 0;
            for(unsigned mate=0;mate<2;++mate) {
                Word f=0,r=0;
                for(unsigned i=0;i<150;++i) {
                    auto base=(raw[38*mate+i/4]>>(6-2*(i%4)))&3u;
                    f=((f<<2)|base)&word_mask;
                    r=(r>>2)|(Word(3-base)<<74);
                    if(i>=37 && std::min(f,r)<best) {
                        best=std::min(f,r);
                        location=static_cast<uint16_t>((2*mate+(r<f))*150+i-37);
                    }
                }
            }
            landmarks.write(reinterpret_cast<const char*>(&location),sizeof(location));
            cursor=next;
        }
        if(!sequences.eof() || sequences.gcount()!=0 || offsets.peek()!=EOF) throw std::runtime_error("inconsistent group input");
        grid.write(reinterpret_cast<const char*>(planes.data()),planes.size()*sizeof(Pixel));
        grid.close(); ports.close(); landmarks.close();
        std::vector<uint32_t> starts(area+1,0);
        for (uint32_t i=0;i<area;++i) starts[i+1]=starts[i]+counts[i];
        std::ofstream tile_offsets(argv[6],std::ios::binary), tile_members(argv[7],std::ios::binary);
        tile_offsets.exceptions(std::ios::badbit|std::ios::failbit);
        tile_members.exceptions(std::ios::badbit|std::ios::failbit);
        tile_offsets.write(reinterpret_cast<const char*>(starts.data()),starts.size()*sizeof(uint32_t));
        std::vector<uint32_t> members(2*groups);
        std::ifstream saved(argv[3],std::ios::binary);
        saved.exceptions(std::ios::badbit|std::ios::failbit);
        Views views;
        for (uint32_t g=0;g<groups;++g) {
            saved.read(reinterpret_cast<char*>(&views),sizeof(views));
            for(unsigned m=0;m<2;++m) members[starts[tile(views,m)]++]=2*g+m;
        }
        tile_members.write(reinterpret_cast<const char*>(members.data()),members.size()*sizeof(uint32_t));
        tile_offsets.close(); tile_members.close();
        return 0;
    } catch(const std::exception& e) {std::cerr<<e.what()<<"\n";return 1;}
}
