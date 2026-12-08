// Empirical read concordance against an explicit diploid benchmark mask.
#include <htslib/sam.h>
#include <zlib.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
using Int = int64_t;
struct Intervals {
    std::vector<std::pair<Int,Int>> v;
    Int overlap(Int a,Int b) const {
        auto it=std::lower_bound(v.begin(),v.end(),a,[](const std::pair<Int,Int>& x,Int p){return x.second<=p;});
        Int n=0; for(;it!=v.end()&&it->first<b;++it)n+=std::max<Int>(0,std::min(b,it->second)-std::max(a,it->first));
        return n;
    }
    bool has(Int p) const{return p>=0&&overlap(p,p+1)==1;}
    void finish(){std::sort(v.begin(),v.end());std::vector<std::pair<Int,Int>> out;
        for(auto x:v){if(!out.empty()&&x.first<=out.back().second)out.back().second=std::max(out.back().second,x.second);else out.push_back(x);}v.swap(out);}
};
double qscore(Int e,Int n){return !n?NAN:(!e?INFINITY:-10*std::log10(double(e)/n));}
std::string num(double x){if(std::isnan(x))return "NA";if(std::isinf(x))return "Inf";std::ostringstream o;o<<std::setprecision(12)<<x;return o.str();}
std::string ratio(Int a,Int b){return b?num(double(a)/b):"NA";}
struct Count {
    Int m=0,s=0,i=0,d=0,hs=0,hi=0,hd=0;
    Int den() const{return m+s+i+d;}
    Int query() const{return m+s+i;}
    Int errors(bool adjusted) const{return s+i+d-(adjusted?hs+hi+hd:0);}
    double capped(bool adjusted) const{return den()?std::min(qscore(errors(adjusted),den()),10*std::log10(1.0+query())):NAN;}
    void add(const Count& c){m+=c.m;s+=c.s;i+=c.i;d+=c.d;hs+=c.hs;hi+=c.hi;hd+=c.hd;}
};
struct Stats {
    Int input=0,bases=0,mapped=0,aligned=0,clipped=0,lowmq=0,evaluated=0,zero=0,masked=0,excluded_i=0;
    Count c;Int passes[3]={0,0,0},yield[3]={0,0,0};std::vector<double> qs;
    void add(const Count& x,bool adj,Int length,bool ismapped,int mq,int cutoff,Int aq,Int clip,Int mask,Int exi){
        ++input;bases+=length;if(!ismapped)return;++mapped;aligned+=aq;clipped+=clip;
        if(mq<cutoff){++lowmq;return;}masked+=mask;excluded_i+=exi;if(!x.den())return;
        ++evaluated;c.add(x);if(!x.errors(adj))++zero;double q=x.capped(adj);qs.push_back(q);
        for(int j=0;j<3;++j)if(q+1e-10>=20+10*j){++passes[j];yield[j]+=x.query();}
    }
    double quantile(double p)const{if(qs.empty())return NAN;return qs[std::max<size_t>(1,std::ceil(p*qs.size()))-1];}
};
struct Block{Int a,b,q,n;int op;};
struct Het{Int a,b;std::string ref,alt;};
std::vector<Intervals> load_bed(const std::string& file,sam_hdr_t* hdr){
    std::ifstream in(file);if(!in)throw std::runtime_error("Cannot open BED: "+file);
    std::vector<Intervals> out(hdr->n_targets);std::string line;
    while(std::getline(in,line)){if(line.empty()||line[0]=='#')continue;std::istringstream row(line);std::string chr;Int a,b;
        if(!(row>>chr>>a>>b))throw std::runtime_error("Malformed BED row");int tid=sam_hdr_name2tid(hdr,chr.c_str());
        if(tid<0||a<0||b<=a||b>hdr->target_len[tid])throw std::runtime_error("BED/header coordinate mismatch: "+chr);
        out[tid].v.push_back({a,b});}
    for(auto& b:out)b.finish();return out;
}
std::vector<std::vector<Het>> load_hets(const std::string& path,sam_hdr_t* hdr){
    std::vector<std::vector<Het>> out(hdr->n_targets);if(path.empty())return out;
    std::ifstream in(path);if(!in)throw std::runtime_error("Cannot open HET BED");std::string line;Int n=0;
    while(std::getline(in,line)){if(line.empty()||line[0]=='#')continue;std::istringstream row(line);std::string chr,name;Het h;
        if(!(row>>chr>>h.a>>h.b>>name))throw std::runtime_error("Malformed HET BED");
        int tid=sam_hdr_name2tid(hdr,chr.c_str());if(tid<0)throw std::runtime_error("HET/header mismatch: "+chr);
        size_t z=name.rfind('_'),y=name.rfind('_',z-1),x=name.rfind('_',y-1);
        if(z==std::string::npos||y==std::string::npos||x==std::string::npos)throw std::runtime_error("Malformed HET allele name");
        h.ref=name.substr(x+1,y-x-1);h.alt=name.substr(y+1,z-y-1);
        if(h.ref=="*")h.ref="";if(h.alt=="*")h.alt="";
        if(h.a<0||h.b<h.a||h.b>hdr->target_len[tid]||Int(h.ref.size())!=h.b-h.a)throw std::runtime_error("HET span mismatch");
        if(h.ref.find_first_not_of("ACGT")!=std::string::npos||h.alt.find_first_not_of("ACGT")!=std::string::npos)continue;
        out[tid].push_back(std::move(h));++n;}
    for(auto& v:out)std::sort(v.begin(),v.end(),[](const Het& a,const Het& b){return a.a<b.a;});
    std::cerr<<"Loaded benchmark HET alleles "<<n<<"\n";return out;
}
void het_matches(const std::vector<Het>& vars,const std::vector<Block>& blocks,const Intervals& callable,
                 bam1_t* aln,Intervals& matched,std::set<size_t>& insertions,Int& events){
    Int start=aln->core.pos,end=bam_endpos(aln);uint8_t* seq=bam_get_seq(aln);
    auto h=std::upper_bound(vars.begin(),vars.end(),start,[](Int p,const Het& h){return p<h.a;});
    auto append=[&](std::string& s,Int q,Int n){for(Int k=0;k<n;++k)s+=seq_nt16_str[bam_seqi(seq,q+k)];};
    auto aligned_query_flank=[&](Int p){
        auto b=std::lower_bound(blocks.begin(),blocks.end(),p,[](const Block& b,Int p){return b.b<=p;});
        return b!=blocks.end()&&b->a<=p&&p<b->b&&(b->op==BAM_CEQUAL||b->op==BAM_CDIFF);
    };
    for(;h!=vars.end()&&h->a<end;++h){
        // Require both reference flanks, the full allele, and callable coordinates.
        if(h->b>=end||!callable.has(h->a-1)||!callable.has(h->b)||callable.overlap(h->a,h->b)!=h->b-h->a)continue;
        // A deletion extending outside the official allele is not that ALT allele.
        // Both bracketing reference positions must have actual aligned query bases.
        if(!aligned_query_flank(h->a-1)||!aligned_query_flank(h->b))continue;
        if(h->alt.size()>size_t(aln->core.l_qseq))continue;
        auto b=std::lower_bound(blocks.begin(),blocks.end(),h->a,[](const Block& b,Int p){return b.b<p;});
        std::string allele;std::vector<size_t> ins;Int covered=0;
        for(;b!=blocks.end()&&b->a<=h->b;++b){
            if(b->op==BAM_CINS){if(b->a>=h->a&&b->a<=h->b){append(allele,b->q,b->n);ins.push_back(b-blocks.begin());}}
            else{Int a=std::max(h->a,b->a),z=std::min(h->b,b->b);if(z>a){covered+=z-a;if(b->op!=BAM_CDEL)append(allele,b->q+a-b->a,z-a);}}
            if(allele.size()>h->alt.size())break;
        }
        if(covered==h->b-h->a&&allele==h->alt){
            if(h->b>h->a)matched.v.push_back({h->a,h->b});
            insertions.insert(ins.begin(),ins.end());++events;
        }
    }
    matched.finish();
}
Int intersect_overlap(const Intervals& a,const Intervals& b,Int start,Int end){
    auto it=std::lower_bound(a.v.begin(),a.v.end(),start,[](const std::pair<Int,Int>& x,Int p){return x.second<=p;});Int n=0;
    for(;it!=a.v.end()&&it->first<end;++it)n+=b.overlap(std::max(start,it->first),std::min(end,it->second));return n;
}

#include "md_to_eqx.hpp"

int main(int argc,char** argv){try{
    std::map<std::string,std::string> args;for(int k=1;k<argc;++k){std::string key=argv[k];if(key=="--pilot"){args[key]="1";continue;}if(k+1==argc)throw std::runtime_error("Missing argument");args[key]=argv[++k];}
    for(auto key:{"--bed","--sample","--out"})if(!args.count(key))throw std::runtime_error(std::string("Required: ")+key);
    bool pilot=args.count("--pilot");std::unordered_map<std::string,bool> ids;
    if(!pilot){std::ifstream in(args.at("--ids"));if(!in)throw std::runtime_error("Cannot open source IDs");std::string id;
        while(std::getline(in,id)){if(!id.empty()&&id.back()=='\r')id.pop_back();if(id.empty())continue;if(!ids.emplace(id,false).second)throw std::runtime_error("Duplicate source ID");}
        if(ids.empty())throw std::runtime_error("Empty source IDs");std::cerr<<"Expected primary reads "<<ids.size()<<"\n";}
    samFile* input=sam_open(args.count("--input")?args["--input"].c_str():"-","r");if(!input)throw std::runtime_error("Cannot open alignments");
    if(args.count("--threads")) hts_set_threads(input,std::stoi(args["--threads"]));
    sam_hdr_t* hdr=sam_hdr_read(input);if(!hdr)throw std::runtime_error("Missing SAM header");
    std::vector<std::string> regions={"all_callable"};std::vector<std::vector<Intervals>> beds={load_bed(args["--bed"],hdr)};
    Int callable_bp=0;for(const auto& chrom:beds[0])for(auto x:chrom.v)callable_bp+=x.second-x.first;
    if(!callable_bp)throw std::runtime_error("Empty callable BED");
    if(args.count("--strata")){std::ifstream in(args["--strata"]);if(!in)throw std::runtime_error("Cannot open strata manifest");std::string name,path;
        while(in>>name>>path){regions.push_back(name);beds.push_back(load_bed(path,hdr));}}
    for(size_t g=1;g<beds.size();++g)for(int t=0;t<hdr->n_targets;++t)for(auto x:beds[g][t].v)
        if(beds[0][t].overlap(x.first,x.second)!=x.second-x.first)throw std::runtime_error("Stratum extends outside callable BED");
    auto hets=load_hets(args.count("--hets")?args["--hets"]:"",hdr);
    std::vector<std::vector<Count>> sums(regions.size(),std::vector<Count>(8));
    const char* profiles[4]={"small_indel_het_adjusted","small_indel_raw","all_indel_het_adjusted","all_indel_raw"};
    Stats stats[4][2];Int primary=0,secondary=0,supplementary=0,total_het_events=0;
    gzFile per=gzopen((args["--out"]+".reads.tsv.gz.tmp").c_str(),"wb3");if(!per)throw std::runtime_error("Cannot open output");gzbuffer(per,1024*1024);
    auto write=[&](const std::string& s){if(gzwrite(per,s.data(),s.size())!=int(s.size()))throw std::runtime_error("Output write failed");};
    write("read_id\tread_length\tmapped\tcontig\tstart0\tmapq\taligned_query_bases\tclipped_bases\tmatch_bases\tsubstitution_bases\tinsertion_bases_all\tdeletion_bases_all\tinsertion_bases_le50\tdeletion_bases_le50\thet_substitution_bases\thet_insertion_bases_all\thet_deletion_bases_all\thet_insertion_bases_le50\thet_deletion_bases_le50\tmasked_reference_columns\texcluded_insertion_bases\thet_allele_matches\tcallable_query_bases_all\tcallable_query_bases_small\tQ_small_het_adjusted\tQ_small_raw\tQ_all_het_adjusted\tQ_all_raw\tQ_all_raw_uncapped\n");
    bam1_t* aln=bam_init1();int rc;
    while((rc=sam_read1(input,hdr,aln))>=0){
        if(aln->core.flag&BAM_FSECONDARY){++secondary;continue;}if(aln->core.flag&BAM_FSUPPLEMENTARY){++supplementary;continue;}
        std::string name=bam_get_qname(aln);auto it=ids.find(name);
        if(pilot){if(it!=ids.end())throw std::runtime_error("Duplicate primary read: "+name);ids.emplace(name,true);}
        else{if(it==ids.end())throw std::runtime_error("Read absent from source IDs: "+name);if(it->second)throw std::runtime_error("Duplicate primary read: "+name);it->second=true;}
        ++primary;bool mapped=!(aln->core.flag&BAM_FUNMAP);Int length=aln->core.l_qseq,aq=0,clip=0,masked=0,exi=0,hevents=0;
        std::vector<std::vector<Count>> counts(regions.size(),std::vector<Count>(2));
        if(mapped){int tid=aln->core.tid;if(tid<0||tid>=hdr->n_targets)throw std::runtime_error("Invalid reference tid");
            Int pos=aln->core.pos,q=0,end=bam_endpos(aln);std::vector<Block> blocks;auto eqx=eqx_cigar(aln);const uint32_t* cigar=eqx.data();
            for(size_t k=0;k<eqx.size();++k){int op=bam_cigar_op(cigar[k]);Int n=bam_cigar_oplen(cigar[k]);
                if(op==BAM_CEQUAL||op==BAM_CDIFF||op==BAM_CDEL){blocks.push_back({pos,pos+n,q,n,op});
                    for(size_t g=0;g<regions.size();++g){Int good=beds[g][tid].overlap(pos,pos+n);
                        if(g==0)masked+=n-good;for(int mode=0;mode<2;++mode){Count& c=counts[g][mode];
                            if(op==BAM_CEQUAL)c.m+=good;else if(op==BAM_CDIFF)c.s+=good;else if(mode==1||n<=50)c.d+=good;}}
                    pos+=n;if(op!=BAM_CDEL){q+=n;aq+=n;}
                }else if(op==BAM_CINS){blocks.push_back({pos,pos,q,n,op});
                    for(size_t g=0;g<regions.size();++g){bool good=pos>aln->core.pos&&pos<end&&beds[g][tid].has(pos-1)&&beds[g][tid].has(pos);
                        if(g==0&&!good)exi+=n;if(good)for(int mode=0;mode<2;++mode)if(mode==1||n<=50)counts[g][mode].i+=n;}
                    q+=n;aq+=n;
                }else if(op==BAM_CSOFT_CLIP){q+=n;clip+=n;}else if(op==BAM_CHARD_CLIP){length+=n;clip+=n;}
                else if(op!=BAM_CPAD)throw std::runtime_error("Require genomic EQX CIGAR, M/N unsupported: "+name);
            }
            if(q!=aln->core.l_qseq||pos!=end)throw std::runtime_error("CIGAR length mismatch");
            Intervals matched;std::set<size_t> hins;het_matches(hets[tid],blocks,beds[0][tid],aln,matched,hins,hevents);total_het_events+=hevents;
            for(size_t k=0;k<blocks.size();++k){const auto& b=blocks[k];if(b.op==BAM_CEQUAL)continue;
                for(size_t g=0;g<regions.size();++g){Int good=0;
                    if(b.op==BAM_CINS){if(hins.count(k)&&b.a>aln->core.pos&&b.a<end&&beds[g][tid].has(b.a-1)&&beds[g][tid].has(b.a))good=b.n;}
                    else good=intersect_overlap(matched,beds[g][tid],b.a,b.b);
                    for(int mode=0;mode<2;++mode){Count& c=counts[g][mode];if(b.op==BAM_CDIFF)c.hs+=good;else if(mode==1||b.n<=50){if(b.op==BAM_CINS)c.hi+=good;else c.hd+=good;}}
                }
            }
        }
        for(int p=0;p<4;++p){int mode=p/2;bool adjusted=p%2==0;const Count& c=counts[0][mode];
            if(c.hs>c.s||c.hi>c.i||c.hd>c.d)throw std::runtime_error("HET exemptions exceed raw errors");
            for(int filter=0;filter<2;++filter){stats[p][filter].add(c,adjusted,length,mapped,aln->core.qual,filter?20:0,aq,clip,masked,exi);
                if(mapped&&aln->core.qual>=(filter?20:0))for(size_t g=0;g<regions.size();++g)sums[g][p*2+filter].add(counts[g][mode]);}}
        const Count& a=counts[0][1];const Count& s=counts[0][0];std::ostringstream row;
        row<<name<<'\t'<<length<<'\t'<<mapped<<'\t'<<(mapped?hdr->target_name[aln->core.tid]:"*")<<'\t'<<(mapped?aln->core.pos:-1)<<'\t'<<int(aln->core.qual)<<'\t'
           <<aq<<'\t'<<clip<<'\t'<<a.m<<'\t'<<a.s<<'\t'<<a.i<<'\t'<<a.d<<'\t'<<s.i<<'\t'<<s.d<<'\t'<<a.hs<<'\t'<<a.hi<<'\t'<<a.hd<<'\t'<<s.hi<<'\t'<<s.hd<<'\t'
           <<masked<<'\t'<<exi<<'\t'<<hevents<<'\t'<<a.query()<<'\t'<<s.query();
        for(int p=0;p<4;++p)row<<'\t'<<num(counts[0][p/2].capped(p%2==0));row<<'\t'<<num(qscore(a.errors(false),a.den()))<<'\n';write(row.str());
        if(primary%100000==0)std::cerr<<"Primary reads processed "<<primary<<"\n";
    }
    if(rc< -1)throw std::runtime_error("Alignment stream corrupt or truncated");if(!primary)throw std::runtime_error("No primary alignments");
    if(!pilot)for(auto& x:ids)if(!x.second)throw std::runtime_error("Missing source primary read: "+x.first);
    if(gzclose(per)!=Z_OK)throw std::runtime_error("Gzip close failed");bam_destroy1(aln);sam_hdr_destroy(hdr);sam_close(input);
    std::ofstream out(args["--out"]+".summary.tsv.tmp");
    out<<"platform\tdepth\tprofile\tmapq_min\tinput_reads\tinput_bases\tmapped_reads\tprimary_aligned_query_bases\tprimary_clipped_bases\tlow_mapq_reads\tevaluated_reads\tmatch_bases\tsubstitution_bases_raw\tinsertion_bases_raw\tdeletion_bases_raw\thet_substitution_bases\thet_insertion_bases\thet_deletion_bases\terror_bases\tcallable_columns\tcallable_query_bases\tmasked_reference_columns\texcluded_insertion_bases\terror_rate\tpooled_empirical_Q\tread_Q_p10\tread_Q_median\tread_Q_p90\tzero_error_reads\tevaluated_read_fraction\tcallable_query_fraction_of_input";
    for(int q:{20,30,40})out<<"\tQ"<<q<<"_reads\tQ"<<q<<"_read_fraction\tQ"<<q<<"_yield_bases\tQ"<<q<<"_yield_fraction";out<<'\n';
    for(int p=0;p<4;++p)for(int f=0;f<2;++f){Stats& s=stats[p][f];std::sort(s.qs.begin(),s.qs.end());bool adj=p%2==0;const Count& c=s.c;
        out<<args["--sample"]<<'\t'<<(pilot?"pilot":(args.count("--depth")?args["--depth"]:"30x"))<<'\t'<<profiles[p]<<'\t'<<(f?20:0)<<'\t'
           <<s.input<<'\t'<<s.bases<<'\t'<<s.mapped<<'\t'<<s.aligned<<'\t'<<s.clipped<<'\t'<<s.lowmq<<'\t'<<s.evaluated<<'\t'
           <<c.m<<'\t'<<c.s<<'\t'<<c.i<<'\t'<<c.d<<'\t'<<c.hs<<'\t'<<c.hi<<'\t'<<c.hd<<'\t'<<c.errors(adj)<<'\t'<<c.den()<<'\t'<<c.query()<<'\t'
           <<s.masked<<'\t'<<s.excluded_i<<'\t'<<ratio(c.errors(adj),c.den())<<'\t'<<num(qscore(c.errors(adj),c.den()))<<'\t'
           <<num(s.quantile(.1))<<'\t'<<num(s.quantile(.5))<<'\t'<<num(s.quantile(.9))<<'\t'<<s.zero<<'\t'<<ratio(s.evaluated,s.input)<<'\t'<<ratio(c.query(),s.bases);
        for(int k=0;k<3;++k)out<<'\t'<<s.passes[k]<<'\t'<<ratio(s.passes[k],s.evaluated)<<'\t'<<s.yield[k]<<'\t'<<ratio(s.yield[k],c.query());out<<'\n';}
    std::ofstream strat(args["--out"]+".stratified.tsv.tmp");strat<<"platform\tregion\tprofile\tmapq_min\tmatch_bases\tsubstitution_bases_raw\tinsertion_bases_raw\tdeletion_bases_raw\thet_substitution_bases\thet_insertion_bases\thet_deletion_bases\terror_bases\tcallable_columns\terror_rate\tpooled_empirical_Q\n";
    for(size_t g=0;g<regions.size();++g)for(int p=0;p<4;++p)for(int f=0;f<2;++f){const Count& c=sums[g][p*2+f];bool adj=p%2==0;
        strat<<args["--sample"]<<'\t'<<regions[g]<<'\t'<<profiles[p]<<'\t'<<(f?20:0)<<'\t'<<c.m<<'\t'<<c.s<<'\t'<<c.i<<'\t'<<c.d<<'\t'<<c.hs<<'\t'<<c.hi<<'\t'<<c.hd<<'\t'<<c.errors(adj)<<'\t'<<c.den()<<'\t'<<ratio(c.errors(adj),c.den())<<'\t'<<num(qscore(c.errors(adj),c.den()))<<'\n';}
    out.close();strat.close();if(!out||!strat)throw std::runtime_error("Summary output write failed");
    for(auto suffix:{".reads.tsv.gz",".summary.tsv",".stratified.tsv"})if(std::rename((args["--out"]+suffix+".tmp").c_str(),(args["--out"]+suffix).c_str()))throw std::runtime_error("Output rename failed");
    std::ofstream audit(args["--out"]+".audit.tsv");audit<<"primary_records\t"<<primary<<"\nsecondary_records_ignored\t"<<secondary<<"\nsupplementary_records_ignored\t"<<supplementary<<"\nmatched_official_het_alleles\t"<<total_het_events<<'\n';
    std::cerr<<"Complete primary reads "<<primary<<"\n";return 0;
}catch(const std::exception& e){std::cerr<<"ERROR: "<<e.what()<<'\n';return 1;}}
