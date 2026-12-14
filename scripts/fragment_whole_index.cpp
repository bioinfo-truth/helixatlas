// Disk-backed, lossless PE150 sequence-group postings. Native numeric files are little endian.
#include <algorithm>
#include <array>
#include <cctype>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <deque>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <cstdio>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <sqlite3.h>
#include <zlib.h>

namespace fs = std::filesystem;
using std::string;
using std::vector;
using std::uint32_t;
using std::uint64_t;
constexpr unsigned L = 150, W = 25, M = 15, SHARDS = 64, PACK = (L+3)/4;
constexpr uint32_t NONE = UINT32_MAX;
static_assert(__BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__, "little-endian file format");

int base(char c) {
    switch(c) { case 'A':return 0;case 'C':return 1;case 'G':return 2;case 'T':return 3;default:return -1; }
}
uint32_t rank_word(uint32_t x) {
    x ^= x >> 16; x *= 0x7feb352d; x ^= x >> 15; x *= 0x846ca68b; return x ^ (x >> 16);
}
// Every valid 25-mer emits one canonical selected 15-mer, independently of its flanks.
void minimizers(std::string_view seq, vector<uint32_t>& out) {
    constexpr unsigned window=W-M+1;
    std::array<uint32_t,window+1> values, positions;
    size_t head=0,end=0,valid=0;
    uint32_t forward=0, reverse=0;
    for (size_t i=0;i<seq.size();++i) {
        int b=base(seq[i]);
        if (b<0) {head=end=valid=0;forward=reverse=0;continue;}
        forward=((forward<<2)|unsigned(b)) & ((1u<<(2*M))-1);
        reverse=(reverse>>2)|(unsigned(3-b)<<(2*(M-1)));
        if (++valid<M) continue;
        const uint32_t rank=rank_word(std::min(forward,reverse));
        while(end>head && positions[head%(window+1)]+window<=i) ++head;
        while(end>head && values[(end-1)%(window+1)]>=rank) --end;
        values[end%(window+1)]=rank;positions[end%(window+1)]=i;++end;
        if (valid>=W && (out.empty()||out.back()!=values[head%(window+1)])) out.push_back(values[head%(window+1)]);
    }
}
string packed(const string& a,const string& b) {
    string key(2*PACK,0);
    const string* mate[2]={&a,&b};
    for (size_t m=0;m<2;++m) for(size_t i=0;i<L;++i)
        key[m*PACK+i/4] |= static_cast<char>(unsigned(base((*mate[m])[i])) << (6-2*(i%4)));
    return key;
}
void unpack(const unsigned char* src, char* dest) {
    for(size_t i=0;i<L;++i) dest[i]="ACGT"[(src[i/4] >> (6-2*(i%4)))&3];
}
template<class T> void emit(std::ofstream& f,T x) { f.write(reinterpret_cast<const char*>(&x),sizeof(x)); }
std::ofstream output(const fs::path& p) {
    std::ofstream f;
    f.exceptions(std::ios::badbit|std::ios::failbit);
    f.open(p,std::ios::binary);
    return f;
}
template<class T> void write_vec(const fs::path& p,const vector<T>& v) {
    auto f=output(p);
    if(!v.empty())f.write(reinterpret_cast<const char*>(v.data()),v.size()*sizeof(T));
    f.close();
}
struct Reader {
    gzFile f;
    explicit Reader(const char* p):f(gzopen(p,"rb")) {
        if(!f)throw std::runtime_error(string("cannot open ")+p);
        gzbuffer(f,1<<18);
    }
    ~Reader(){gzclose(f);}
    bool line(string& dst) {
        dst.clear();char buf[4096];
        while (gzgets(f,buf,sizeof(buf))) {
            dst+=buf;
            if(!dst.empty() && dst.back()=='\n') {dst.pop_back();if(!dst.empty()&&dst.back()=='\r')dst.pop_back();return true;}
        }
        if(!gzeof(f))throw std::runtime_error("FASTQ input read error");
        return !dst.empty();
    }
};
struct Record {string title,seq,qual;};
bool read(Reader& r,Record& v) {
    if(!r.line(v.title))return false;
    string sep;
    if(v.title.empty()||v.title[0]!='@'|| !r.line(v.seq)|| !r.line(sep)||sep.empty()||sep[0]!='+'||
        !r.line(v.qual)|| v.seq.size()!=v.qual.size()) throw std::runtime_error("invalid four-line FASTQ record");
    return true;
}
string identifier(const string& title,int mate) {
    auto end=title.find_first_of(" \t",1);
    string id=title.substr(1,end==string::npos?end:end-1);
    if(end!=string::npos){
        auto n=title.find_first_not_of(" \t",end);
        if(n!=string::npos && n+1<title.size() && title[n+1]==':' && (title[n]=='1'||title[n]=='2') && title[n]!=char('0'+mate))
            throw std::runtime_error("FASTQ mate role conflict: "+id);
    }
    if(id.size()>2 && (id.compare(id.size()-2,2,"/1")==0||id.compare(id.size()-2,2,"/2")==0)) {
        if(id.back()!=char('0'+mate))throw std::runtime_error("FASTQ mate suffix conflict: "+id);
        id.resize(id.size()-2);
    }
    if(id.empty())throw std::runtime_error("empty physical identifier");
    return id;
}
struct Identity {
    sqlite3* db=nullptr;sqlite3_stmt* add=nullptr;sqlite3_stmt* add_case=nullptr;
    void sql(const char* s) {if(sqlite3_exec(db,s,nullptr,nullptr,nullptr)!=SQLITE_OK)throw std::runtime_error(sqlite3_errmsg(db));}
    explicit Identity(const fs::path& p) {
        if(sqlite3_open(p.c_str(),&db)!=SQLITE_OK)throw std::runtime_error("cannot open identity database");
        sql("PRAGMA journal_mode=OFF; PRAGMA synchronous=OFF; PRAGMA cache_size=-65536;"
            "CREATE TABLE physical(id TEXT PRIMARY KEY,ordinal INTEGER NOT NULL,category INTEGER NOT NULL,kept INTEGER) WITHOUT ROWID;"
            "CREATE TABLE raw_case(kept INTEGER PRIMARY KEY,mask BLOB NOT NULL); BEGIN;");
        if(sqlite3_prepare_v2(db,"INSERT INTO physical VALUES(?,?,?,?)",-1,&add,nullptr)!=SQLITE_OK)throw std::runtime_error(sqlite3_errmsg(db));
    }
    void save_case(uint32_t kept, const std::array<unsigned char,38>& mask) {
        if (!add_case && sqlite3_prepare_v2(db,"INSERT INTO raw_case VALUES(?,?)",-1,&add_case,nullptr)!=SQLITE_OK)
            throw std::runtime_error(sqlite3_errmsg(db));
        sqlite3_bind_int64(add_case,1,kept);
        sqlite3_bind_blob(add_case,2,mask.data(),mask.size(),SQLITE_STATIC);
        if (sqlite3_step(add_case)!=SQLITE_DONE) throw std::runtime_error(sqlite3_errmsg(db));
        sqlite3_reset(add_case);
        sqlite3_clear_bindings(add_case);
    }
    void put(const string& id,uint64_t ordinal,int category,uint32_t kept) {
        sqlite3_bind_text(add,1,id.data(),static_cast<int>(id.size()),SQLITE_STATIC);
        sqlite3_bind_int64(add,2,ordinal);sqlite3_bind_int(add,3,category);
        if(category==0)sqlite3_bind_int64(add,4,kept);else sqlite3_bind_null(add,4);
        if(sqlite3_step(add)!=SQLITE_DONE)throw std::runtime_error("physical ID "+id+": "+sqlite3_errmsg(db));
        sqlite3_reset(add);sqlite3_clear_bindings(add);
    }
    ~Identity(){sqlite3_finalize(add_case);sqlite3_finalize(add);sqlite3_close(db);}
};
constexpr const char* ADAPTER[]={"AGATCGGAAGAGCACACGTCTGAAC","AGATCGGAAGAGCGTCGTGTAGGGA"};
size_t effective(const string& s) {
    size_t end=s.size();
    for(const char* a:ADAPTER)end=std::min(end,s.find(a));
    // Fallback compares upper-case strings just as clip_exact_prefix does.
    if(s.find_first_of("acgt")!=string::npos) {
        string upper=s;for(char& c:upper)c=std::toupper(static_cast<unsigned char>(c));
        for(const char* a:ADAPTER)end=std::min(end,upper.find(a));
    }
    return end;
}
struct Counts {
    uint64_t n=0,groups=0,postings=0,shorts=0,unsupported=0,hash=0,ambiguous=0,ready=0,lowercase_pairs=0;
};
Counts index_stream(const fs::path& dir,const char* raw1,const char* raw2,const char* trim1,const char* trim2) {
    Reader r1(raw1),r2(raw2),t1(trim1),t2(trim2);
    Identity ids(dir/"physical.sqlite");
    auto names=output(dir/"names.bin"), offsets=output(dir/"name-offsets.u64");
    auto qualities=output(dir/"quality.bin"), tails=output(dir/"raw-tails.bin"), seqs=output(dir/"sequences.bin");
    std::array<std::ofstream,SHARDS> shards;
    for(size_t i=0;i<SHARDS;++i)shards[i]=output(dir/("part-"+std::to_string(i)));
    std::unordered_map<string,uint32_t> groups;
    vector<uint32_t> rows, counts,keys;
    Counts c;uint64_t name_offset=0;
    Record a,b,x,y;emit(offsets,name_offset);
    for(;;) {
        bool has=read(r1,a);
        if(read(r2,b)!=has||read(t1,x)!=has||read(t2,y)!=has)throw std::runtime_error("different paired FASTQ EOF");
        if(!has)break;
        ++c.n;
        string id=identifier(a.title,1);
        if(identifier(b.title,2)!=id || x.title!=a.title || y.title!=b.title ||
           x.seq!=a.seq.substr(0,x.seq.size()) || y.seq!=b.seq.substr(0,y.seq.size()) ||
           x.qual!=a.qual.substr(0,x.qual.size()) || y.qual!=b.qual.substr(0,y.qual.size()) ||
           x.seq.size()>L || y.seq.size()>L)throw std::runtime_error("native/trimmed FASTQ mismatch: "+id);
        int cat=0;
        if (a.seq.size()!=b.seq.size() || (a.seq.size()!=L && a.seq.size()!=L+1)){cat=1;++c.unsupported;}
        else if (effective(x.seq)!=L || effective(y.seq)!=L){cat=2;++c.shorts;}
        else if (!(crc32(0,reinterpret_cast<const Bytef*>(id.data()),id.size())%8)){cat=3;++c.hash;}
        // Legacy PE150 observations uppercase both mates before A/C/G/T validation.
        // Preserve any original lower-case characters separately for lossless get_raw().
        std::array<unsigned char,38> mask{};
        bool lower=false;
        if(!cat){
            string* mates[2]={&x.seq,&y.seq};
            for(unsigned mate=0;mate<2;++mate) {
                if (mates[mate]->find_first_not_of("ACGT")==string::npos) continue;
                for(unsigned i=0;i<L;++i) {
                    auto& ch=(*mates[mate])[i];
                    if(ch>='a' && ch<='z'){
                        unsigned at=mate*L+i;
                        mask[at/8]|=1u<<(at%8);
                        ch=static_cast<char>(ch-'a'+'A');
                        lower=true;
                    }
                    if(base(ch)<0)cat=4;
                }
            }
            if(cat==4)++c.ambiguous;
        }
        if(c.ready>=UINT32_MAX)throw std::runtime_error("index physical 32-bit capacity exceeded");
        ids.put(id,c.n,cat,static_cast<uint32_t>(c.ready));
        if(cat)continue;
        if(lower){ids.save_case(static_cast<uint32_t>(c.ready),mask);++c.lowercase_pairs;}
        ++c.ready;
        auto found=groups.try_emplace(packed(x.seq,y.seq),static_cast<uint32_t>(groups.size()));
        uint32_t g=found.first->second;
        if(found.second) {
            seqs.write(found.first->first.data(),2*PACK);
            counts.push_back(0);
            keys.clear();minimizers(x.seq,keys);minimizers(y.seq,keys);
            std::sort(keys.begin(),keys.end());
            keys.erase(std::unique(keys.begin(),keys.end()),keys.end());
            for(uint32_t key:keys)emit(shards[key>>(32-6)],(uint64_t(key)<<32)|g);
            c.postings+=keys.size();
        }
        ++counts[g];rows.push_back(g);names.write(id.data(),id.size());name_offset+=id.size();emit(offsets,name_offset);
        qualities.write(x.qual.data(),L);qualities.write(y.qual.data(),L);
        const char tail[4]={a.seq.size()>L?a.seq[L]:'\0',a.seq.size()>L?a.qual[L]:'\0',
                            b.seq.size()>L?b.seq[L]:'\0',b.seq.size()>L?b.qual[L]:'\0'};
        tails.write(tail,4);
    }
    ids.sql("COMMIT");c.groups=groups.size();
    groups.clear();groups.rehash(0);
    for(auto& s:shards)s.close();
    names.close();offsets.close();qualities.close();tails.close();seqs.close();
    write_vec(dir/"row-group.u32",rows);
    vector<uint32_t> starts(counts.size()+1);
    for(size_t i=0;i<counts.size();++i)starts[i+1]=starts[i]+counts[i];
    write_vec(dir/"member-offsets.u32",starts);
    vector<uint32_t> members(rows.size());
    for(uint32_t row=0;row<rows.size();++row)members[starts[rows[row]]++]=row;
    write_vec(dir/"members.u32",members);
    return c;
}
void finalize(const fs::path& dir,const Counts& c){
    auto words=output(dir/"keys.u32"), offsets=output(dir/"posting-offsets.u64"),posts=output(dir/"postings.u32");
    uint64_t total=0;
    for(size_t s=0;s<SHARDS;++s){
        auto path=dir/("part-"+std::to_string(s));
        auto bytes=fs::file_size(path);
        if(bytes%8)throw std::runtime_error("invalid posting partition length");
        vector<uint64_t> buffer(bytes/8);
        std::ifstream f(path,std::ios::binary);
        if(bytes&&!f.read(reinterpret_cast<char*>(buffer.data()),bytes))throw std::runtime_error("incomplete partition");
        f.close();std::sort(buffer.begin(),buffer.end());
        bool first=true;uint32_t prev=0;
        for(auto value:buffer) {
            uint32_t key=value>>32, g=uint32_t(value);
            if(first||key!=prev){emit(words,key);emit(offsets,total);first=false;prev=key;}
            emit(posts,g);++total;
        }
        fs::remove(path);
    }
    emit(offsets,total);if(total!=c.postings)throw std::runtime_error("incomplete global postings");
    words.close();offsets.close();posts.close();
}
#ifndef HX_LIBRARY
int main(int argc,char** argv) {
    try {
        if(argc!=6)throw std::runtime_error("usage: index DIR RAW1 RAW2 TRIM1 TRIM2");
        auto began=std::chrono::steady_clock::now();
        auto c=index_stream(argv[1],argv[2],argv[3],argv[4],argv[5]);
        auto mid=std::chrono::steady_clock::now();
        finalize(argv[1],c);
        auto end=std::chrono::steady_clock::now();
        std::printf("{\"input_pairs\":%llu,\"unsupported_length\":%llu,\"short_pairs\":%llu,\"calibration_hash\":%llu,\"uncallable_after_hash_filter\":%llu,\"analysis_ready\":%llu,\"pe150_pairs\":%llu,\"sequence_groups\":%llu,\"postings\":%llu,\"included_with_lowercase_prefix\":%llu,\"classify_ingest_seconds\":%.6f,\"posting_sort_seconds\":%.6f}\n",
        (unsigned long long)c.n,(unsigned long long)c.unsupported,(unsigned long long)c.shorts,(unsigned long long)c.hash,(unsigned long long)c.ambiguous,
        (unsigned long long)c.ready,(unsigned long long)(c.ready+c.hash+c.ambiguous),(unsigned long long)c.groups,(unsigned long long)c.postings,(unsigned long long)c.lowercase_pairs,
        std::chrono::duration<double>(mid-began).count(),std::chrono::duration<double>(end-mid).count());
        return 0;
    }catch(const std::exception& e){std::fprintf(stderr,"%s\n",e.what());return 1;}
}
#endif

#ifdef HX_LIBRARY
template<class T> class Column {
    const T* p_=nullptr;size_t bytes_=0;
public:
    explicit Column(const fs::path& path) {
        int fd=open(path.c_str(),O_RDONLY);
        if(fd<0)throw std::runtime_error("missing column "+path.string());
        struct stat st{};
        if(fstat(fd,&st)<0 || st.st_size%sizeof(T)) {close(fd);throw std::runtime_error("invalid column length");}
        bytes_=st.st_size;
        if(bytes_){
            void* raw=mmap(nullptr,bytes_,PROT_READ,MAP_PRIVATE,fd,0);
            if(raw==MAP_FAILED){close(fd);throw std::runtime_error("cannot map "+path.string());}
            p_=static_cast<const T*>(raw);
        }
        close(fd);
    }
    ~Column(){if(p_)munmap(const_cast<T*>(p_),bytes_);}
    size_t size() const{return bytes_/sizeof(T);}
    const T* data() const{return p_;}
    const T& operator[](size_t i) const{return p_[i];}
    Column(const Column&)=delete;
};
struct QueryIndex {
    Column<unsigned char> sequences;
    Column<uint32_t> keys, postings,members;
    Column<uint64_t> offsets;
    vector<uint32_t> stamp,result;
    uint32_t generation=0;
    uint64_t stats[4]={};
    explicit QueryIndex(const fs::path& dir):sequences(dir/"sequences.bin"),keys(dir/"keys.u32"),
        postings(dir/"postings.u32"),members(dir/"member-offsets.u32"),offsets(dir/"posting-offsets.u64"),
        stamp(sequences.size()/(2*PACK)){
        if(sequences.size()%(2*PACK) || members.size()!=stamp.size()+1 || offsets.size()!=keys.size()+1 ||
           offsets[offsets.size()-1]!=postings.size())throw std::runtime_error("invalid index column shapes");
    }
    int lookup(const char** queries,size_t n,size_t k,uint64_t group_limit,uint64_t row_limit){
        if(k<W)throw std::runtime_error("k smaller than index window");
        std::fill(stats,stats+4,0);result.clear();
        if(k>L||!n||!keys.size())return 0;
        if(++generation==0){std::fill(stamp.begin(),stamp.end(),0);generation=1;}
        vector<string> orientations;orientations.reserve(2*n);
        vector<uint32_t> keyset;
        for(size_t i=0;i<n;++i){
            string forward(queries[i]);
            string rev;rev.reserve(forward.size());
            for(auto it=forward.rbegin();it!=forward.rend();++it){int b=base(*it);rev.push_back(b<0?'N':"TGCA"[b]);}
            minimizers(forward,keyset);
            orientations.push_back(std::move(forward));orientations.push_back(std::move(rev));
        }
        std::sort(keyset.begin(),keyset.end());keyset.erase(std::unique(keyset.begin(),keyset.end()),keyset.end());
        std::unordered_set<std::string_view> words;
        for(const auto& s:orientations) {
            size_t valid=0;
            for(size_t i=0;i<s.size();++i) {
                valid=base(s[i])<0?0:valid+1;
                if(valid>=k)words.emplace(s.data()+i-k+1,k);
            }
        }
        if(words.empty())return 0;
        stats[0]=keyset.size();
        for(uint32_t key:keyset){
            auto ptr=std::lower_bound(keys.data(),keys.data()+keys.size(),key);
            if(ptr==keys.data()+keys.size()||*ptr!=key)continue;
            size_t ix=ptr-keys.data();
            for(uint64_t j=offsets[ix];j<offsets[ix+1];++j){
                ++stats[1];uint32_t g=postings[j];
                if(g>=stamp.size())throw std::runtime_error("invalid sequence-group posting");
                if(stamp[g]==generation)continue;
                stamp[g]=generation;++stats[2];bool ok=false;
                for(unsigned mate=0;!ok&&mate<2;++mate){
                    char bases[L];unpack(sequences.data()+(size_t(g)*2+mate)*PACK,bases);
                    for(unsigned i=0;i+k<=L;++i)if(words.count(std::string_view(bases+i,k))){ok=true;break;}
                }
                if(ok) {
                    result.push_back(g);stats[3]+=members[g+1]-members[g];
                    if(result.size()>group_limit||stats[3]>row_limit)return 1;
                }
            }
        }
        std::sort(result.begin(),result.end());return 0;
    }
};
static thread_local string last_error;
extern "C" const char* hx_error(){return last_error.c_str();}
extern "C" void* hx_open(const char* dir){try{return new QueryIndex(dir);}catch(const std::exception& e){last_error=e.what();return nullptr;}}
extern "C" void hx_close(void* p){delete static_cast<QueryIndex*>(p);}
extern "C" int hx_lookup(void* p,const char** queries,size_t n,size_t k,uint64_t group_limit,uint64_t row_limit,
    const uint32_t** result,size_t* group_count,uint64_t* stats){
    try {
        auto& ix=*static_cast<QueryIndex*>(p);
        int status=ix.lookup(queries,n,k,group_limit,row_limit);
        *result=ix.result.data();*group_count=ix.result.size();
        std::copy(ix.stats,ix.stats+4,stats);return status;
    } catch(const std::exception& e){last_error=e.what();return -1;}
}
#endif
