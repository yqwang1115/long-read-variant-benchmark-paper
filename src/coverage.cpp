// Coverage over reliable reference bases from coordinate-sorted genomic BAM.
#include <htslib/sam.h>
#include <zlib.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
using I = int64_t;
using U = uint64_t;
using Bed = std::vector<std::pair<I,I>>;
struct Read { unsigned char mask=0,seen=0; };
struct Totals { U reads=0,bases=0,mapped=0,nuclear=0,mq20=0,nuclear_mq20=0,supp=0,secondary=0,qcfail=0,duplicate=0; };
const char* profiles[] = {"primary_mapq0","primary_mapq20","primary_supp_mapq0","primary_supp_mapq20"};
void require(bool ok,const std::string& msg){if(!ok)throw std::runtime_error(msg);}
std::string fraction(U a,U b){if(!b)return "NA";std::ostringstream s;s<<std::setprecision(12)<<double(a)/b;return s.str();}
void write_row(std::ofstream& out,int depth,int profile,const std::string& scope,const std::vector<U>& hist){
    U n=0,sum=0;long double squares=0;
    for(size_t k=0;k<hist.size();++k){n+=hist[k];sum+=hist[k]*k;squares+=static_cast<long double>(hist[k])*k*k;}
    require(n>0,"Empty reporting scope");
    auto ge=[&](int d){U v=0;for(size_t k=d;k<hist.size();++k)v+=hist[k];return v;};
    auto quantile=[&](U percent){U count=0,target=(percent*n+99)/100;for(size_t k=0;k<hist.size();++k){count+=hist[k];if(count>=target)return k;}throw std::runtime_error("Quantile failure");};
    long double mean=static_cast<long double>(sum)/n,var=std::max<long double>(0,squares/n-mean*mean);
    out<<depth<<'\t'<<profiles[profile]<<'\t'<<scope<<'\t'<<n<<'\t'<<hist[0]<<'\t'<<sum<<'\t'<<std::setprecision(12)<<double(mean)<<'\t'<<quantile(10)<<'\t'<<quantile(50)<<'\t'<<quantile(90)<<'\t';
    if(mean)out<<double(std::sqrt(var)/mean);else out<<"NA";
    for(int d:{1,5,10,20,30})out<<'\t'<<ge(d)<<'\t'<<fraction(ge(d),n);
    out<<'\n';
}
int main(int argc,char**argv){try{
    std::map<std::string,std::string> a;
    for(int k=1;k<argc;k+=2){require(k+1<argc,"Missing argument value");a[argv[k]]=argv[k+1];}
    for(auto k:{"--input","--bed","--out","--ids10","--ids30","--available"})require(a.count(k),std::string("Required: ")+k);
    std::vector<int> depths={10,30};if(a["--available"]=="50")depths.push_back(50);else require(a["--available"]=="30","Invalid available depth");
    std::unordered_map<std::string,Read> ids;
    std::vector<U> expected(depths.size());
    for(size_t j=0;j<depths.size();++j){
        std::ifstream in(a.at("--ids"+std::to_string(depths[j])));require(bool(in),"Cannot open IDs");std::string id;
        while(std::getline(in,id)){if(!id.empty()&&id.back()=='\r')id.pop_back();require(!id.empty(),"Empty read ID");
            Read& v=ids[id];require(!(v.mask&(1<<j)),"Duplicate subset ID: "+id);v.mask|=1<<j;++expected[j];}
        require(expected[j]>0,"Empty subset");
    }
    for(const auto& x:ids)for(size_t j=0;j+1<depths.size();++j)require(!(x.second.mask&(1<<j))||(x.second.mask&(1<<(j+1))),"Subsets are not nested");
    samFile* in=sam_open(a["--input"].c_str(),"r");require(in,"Cannot open BAM");
    require(hts_set_threads(in,a.count("--threads")?std::stoi(a["--threads"]):3)==0,"Cannot set BAM threads");
    sam_hdr_t* h=sam_hdr_read(in);require(h,"Missing BAM header");
    std::vector<Bed> beds(h->n_targets);std::ifstream bf(a["--bed"]);require(bool(bf),"Cannot open BED");std::string line;
    U bed_size=0;
    while(std::getline(bf,line)){if(line.empty()||line[0]=='#')continue;std::istringstream s(line);std::string c;I x,y;
        require(bool(s>>c>>x>>y),"Malformed BED");int tid=sam_hdr_name2tid(h,c.c_str());require(tid>=0&&0<=x&&x<y&&y<=h->target_len[tid],"BED/header mismatch");
        require(beds[tid].empty()||beds[tid].back().second<x,"BED must be sorted and merged per contig");beds[tid].push_back({x,y});bed_size+=y-x;
    }
    require(bed_size>0,"Empty callable BED");
    std::vector<std::vector<I>> probes(h->n_targets);
    if(a.count("--probes")){std::ifstream f(a["--probes"]);require(bool(f),"Cannot open probes");std::string c;I x,y;
        while(f>>c>>x>>y){int tid=sam_hdr_name2tid(h,c.c_str());require(tid>=0&&y==x+1,"Invalid probe");probes[tid].push_back(x);}
        for(auto& p:probes){std::sort(p.begin(),p.end());require(std::adjacent_find(p.begin(),p.end())==p.end(),"Duplicate probe");}
    }
    std::ofstream summary(a["--out"]+".summary.tsv"),bycontig(a["--out"]+".contigs.tsv"),histout(a["--out"]+".histogram.tsv"),probeout(a["--out"]+".probes.tsv"),readsout(a["--out"]+".reads.tsv");
    require(summary&&bycontig&&histout&&probeout&&readsout,"Cannot create outputs");
    const std::string columns="depth\tprofile\tscope\tcallable_bp\tzero_coverage_bp\tdepth_sum\tmean_depth\tdepth_p10\tdepth_median\tdepth_p90\tdepth_cv\tge1_bp\tge1_fraction\tge5_bp\tge5_fraction\tge10_bp\tge10_fraction\tge20_bp\tge20_fraction\tge30_bp\tge30_fraction\n";
    summary<<columns;bycontig<<columns;histout<<"depth\tprofile\tscope\tobserved_depth\treference_bases\n";probeout<<"depth\tprofile\tcontig\tposition0\tobserved_depth\n";
    std::vector<gzFile> zero(depths.size());
    for(size_t j=0;j<depths.size();++j){zero[j]=gzopen((a["--out"]+"."+std::to_string(depths[j])+"x.uncovered.bed.gz").c_str(),"wb3");require(zero[j],"Cannot open uncovered BED");}
    auto gap=[&](size_t j,int t,I x,I y){std::string s=std::string(h->target_name[t])+"\t"+std::to_string(x)+"\t"+std::to_string(y)+"\n";require(gzwrite(zero[j],s.data(),s.size())==int(s.size()),"BED write failed");};
    const size_t np=depths.size()*4;
    std::vector<Totals> totals(depths.size());
    std::map<std::string,std::vector<std::vector<U>>> grouped;
    std::vector<std::vector<int32_t>> diff;
    int current=-1,last_tid=-1;I last_pos=-1;U processed=0;
    auto flush=[&](){
        if(current<0||beds[current].empty())return;
        std::string chr=h->target_name[current];bool maternal=chr.find("_MATERNAL")!=std::string::npos,paternal=chr.find("_PATERNAL")!=std::string::npos;
        require(maternal||paternal,"Unexpected callable contig naming");
        bool autosome=chr.size()>3&&chr[3]>='0'&&chr[3]<='9';
        std::vector<std::string> groups={"all_nuclear",maternal?"maternal":"paternal"};
        if(autosome){groups.push_back("autosomes");groups.push_back(maternal?"autosomes_maternal":"autosomes_paternal");}
        for(size_t ix=0;ix<np;++ix){auto& d=diff[ix];I value=0,position=0;std::vector<U> hist(1024,0);size_t j=ix/4;int p=ix%4;
            for(auto interval:beds[current]){
                for(;position<interval.first;++position)value+=d[position];
                I start=-1;
                for(;position<interval.second;++position){value+=d[position];require(value>=0&&value<=2147483647,"Invalid coverage depth");
                    if(size_t(value)>=hist.size())hist.resize(size_t(value)+1024,0);++hist[value];d[position]=int32_t(value);
                    if(p==0){if(value==0&&start<0)start=position;if(value>0&&start>=0){gap(j,current,start,position);start=-1;}}
                }
                if(p==0&&start>=0)gap(j,current,start,interval.second);
            }
            for(;position<=I(h->target_len[current]);++position)value+=d[position];
            require(value==0,"Unbalanced coverage events");
            while(hist.size()>1&&!hist.back())hist.pop_back();
            write_row(bycontig,depths[j],p,chr,hist);
            for(size_t k=0;k<hist.size();++k)if(hist[k])histout<<depths[j]<<'\t'<<profiles[p]<<'\t'<<chr<<'\t'<<k<<'\t'<<hist[k]<<'\n';
            for(I pos:probes[current]){auto it=std::upper_bound(beds[current].begin(),beds[current].end(),std::make_pair(pos,I(9223372036854775807LL)));
                require(it!=beds[current].begin()&&pos<(--it)->second,"Probe outside callable region");probeout<<depths[j]<<'\t'<<profiles[p]<<'\t'<<chr<<'\t'<<pos<<'\t'<<d[pos]<<'\n';}
            for(const auto& g:groups){auto& all=grouped[g];if(all.empty())all.resize(np);auto& v=all[ix];if(v.size()<hist.size())v.resize(hist.size(),0);for(size_t k=0;k<hist.size();++k)v[k]+=hist[k];}
        }
        std::cerr<<"Completed contig "<<chr<<"\n";
    };
    auto advance=[&](int target){
        for(int t=current+1;t<=target;++t){flush();diff.clear();current=t;
            if(!beds[t].empty()){diff.resize(np);for(auto& d:diff)d.assign(size_t(h->target_len[t])+1,0);}}
    };
    bam1_t* b=bam_init1();int rc;
    while((rc=sam_read1(in,h,b))>=0){
        const std::string id=bam_get_qname(b);auto it=ids.find(id);require(it!=ids.end(),"BAM read absent from fixed source IDs: "+id);
        int flag=b->core.flag;bool primary=!(flag&(BAM_FSECONDARY|BAM_FSUPPLEMENTARY)),mapped=!(flag&BAM_FUNMAP);
        if(primary){require(!it->second.seen,"Duplicate primary record: "+id);it->second.seen=1;++processed;I length=b->core.l_qseq;
            auto cig=bam_get_cigar(b);for(uint32_t k=0;k<b->core.n_cigar;++k)if(bam_cigar_op(cig[k])==BAM_CHARD_CLIP)length+=bam_cigar_oplen(cig[k]);
            for(size_t j=0;j<depths.size();++j)if(it->second.mask&(1<<j)){auto& t=totals[j];++t.reads;t.bases+=length;
                if(mapped){++t.mapped;if(!beds[b->core.tid].empty())++t.nuclear;if(b->core.qual>=20){++t.mq20;if(!beds[b->core.tid].empty())++t.nuclear_mq20;}}
                if(flag&BAM_FQCFAIL)++t.qcfail;if(flag&BAM_FDUP)++t.duplicate;}
        }else for(size_t j=0;j<depths.size();++j)if(it->second.mask&(1<<j)){if(flag&BAM_FSECONDARY)++totals[j].secondary;else ++totals[j].supp;}
        if(!mapped||(flag&BAM_FSECONDARY))continue;
        int tid=b->core.tid;require(tid>=0&&tid<h->n_targets,"Invalid tid");
        require(tid>last_tid||(tid==last_tid&&b->core.pos>=last_pos),"Input is not coordinate sorted");last_tid=tid;last_pos=b->core.pos;
        if(tid!=current)advance(tid);
        if(beds[tid].empty())continue;
        std::vector<size_t> selected;
        for(size_t j=0;j<depths.size();++j)if(it->second.mask&(1<<j)){if(primary){selected.push_back(j*4);if(b->core.qual>=20)selected.push_back(j*4+1);}selected.push_back(j*4+2);if(b->core.qual>=20)selected.push_back(j*4+3);}
        auto add=[&](I x,I y){if(x==y)return;require(0<=x&&x<y&&y<=h->target_len[tid],"CIGAR outside reference");for(size_t ix:selected){++diff[ix][x];--diff[ix][y];}};
        I pos=b->core.pos,start=-1;auto cig=bam_get_cigar(b);
        for(uint32_t k=0;k<b->core.n_cigar;++k){int op=bam_cigar_op(cig[k]);I n=bam_cigar_oplen(cig[k]);
            if(op==BAM_CMATCH||op==BAM_CEQUAL||op==BAM_CDIFF){if(start<0)start=pos;pos+=n;}
            else if(op==BAM_CDEL||op==BAM_CREF_SKIP){if(start>=0){add(start,pos);start=-1;}pos+=n;}
            else require(op==BAM_CINS||op==BAM_CSOFT_CLIP||op==BAM_CHARD_CLIP||op==BAM_CPAD,"Unsupported CIGAR operation");
        }
        if(start>=0)add(start,pos);
        if(processed&&processed%1000000==0)std::cerr<<"Primary records "<<processed<<"\n";
    }
    require(rc==-1,"BAM read failure or truncation");
    advance(h->n_targets-1);flush();
    for(const auto& r:ids)require(r.second.seen,"Missing primary record: "+r.first);
    for(const auto& g:grouped)for(size_t ix=0;ix<np;++ix){write_row(summary,depths[ix/4],ix%4,g.first,g.second[ix]);
        for(size_t k=0;k<g.second[ix].size();++k)if(g.second[ix][k])histout<<depths[ix/4]<<'\t'<<profiles[ix%4]<<'\t'<<g.first<<'\t'<<k<<'\t'<<g.second[ix][k]<<'\n';}
    readsout<<"depth\tinput_reads\tinput_bases\tprimary_mapped_reads\tnuclear_primary_mapped_reads\tprimary_mapq20_reads\tnuclear_primary_mapq20_reads\tprimary_mapped_fraction\tnuclear_primary_mapped_fraction\tsupplementary_records\tsecondary_records\tqcfail_primary\tduplicate_primary\n";
    for(size_t j=0;j<depths.size();++j){const auto& t=totals[j];require(t.reads==expected[j],"Input read count mismatch");
        readsout<<depths[j]<<'\t'<<t.reads<<'\t'<<t.bases<<'\t'<<t.mapped<<'\t'<<t.nuclear<<'\t'<<t.mq20<<'\t'<<t.nuclear_mq20<<'\t'<<fraction(t.mapped,t.reads)<<'\t'<<fraction(t.nuclear,t.reads)<<'\t'<<t.supp<<'\t'<<t.secondary<<'\t'<<t.qcfail<<'\t'<<t.duplicate<<'\n';
        require(gzclose(zero[j])==Z_OK,"Uncovered BED close failure");}
    summary.close();bycontig.close();histout.close();probeout.close();readsout.close();
    require(summary&&bycontig&&histout&&probeout&&readsout,"Output write failure");
    bam_destroy1(b);sam_hdr_destroy(h);require(sam_close(in)==0,"BAM close failure");
    std::cerr<<"Coverage complete; reliable reference bases "<<bed_size<<"; primary reads "<<processed<<"\n";return 0;
}catch(const std::exception& e){std::cerr<<"ERROR: "<<e.what()<<"\n";return 1;}}
