// Stream 50x FASTQ records absent from the fixed 30x read-ID set.
#include <htslib/kseq.h>
#include <zlib.h>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
KSEQ_INIT(gzFile,gzread)
using U=uint64_t;
void check(bool ok,const std::string& m){if(!ok)throw std::runtime_error(m);}
std::map<std::string,U> stats(const std::string& path){std::ifstream f(path);check(bool(f),"Cannot open source stats");std::map<std::string,U> out;std::string line;
    while(std::getline(f,line)){auto p=line.find('\t');if(p==std::string::npos)continue;auto key=line.substr(0,p);if(key=="kept_reads"||key=="kept_bases")out[key]=std::stoull(line.substr(p+1));}return out;}
int main(int argc,char**argv){try{
    std::map<std::string,std::string>a;for(int i=1;i<argc;i+=2){check(i+1<argc,"Missing value");a[argv[i]]=argv[i+1];}
    std::unordered_map<std::string,bool> all;std::unordered_set<std::string> old;std::string name;
    std::ifstream f50(a.at("--ids50")),f30(a.at("--ids30"));check(bool(f50)&&bool(f30),"Missing ID files");
    while(std::getline(f50,name)){if(!name.empty()&&name.back()=='\r')name.pop_back();check(!name.empty()&&all.emplace(name,false).second,"Duplicate/empty 50x ID");}
    while(std::getline(f30,name)){if(!name.empty()&&name.back()=='\r')name.pop_back();check(all.count(name)&&old.insert(name).second,"30x IDs not unique subset of 50x");}
    auto s50=stats(a.at("--stats50")),s30=stats(a.at("--stats30"));
    check(all.size()==s50.at("kept_reads")&&old.size()==s30.at("kept_reads"),"Source ID/stats mismatch");
    gzFile fq=gzopen(a.at("--fastq").c_str(),"rb");check(fq,"Cannot open 50x FASTQ");gzbuffer(fq,4*1024*1024);kseq_t* seq=kseq_init(fq);int rc;U nr=0,nb=0,nr30=0,nb30=0,nrd=0,nbd=0;
    setvbuf(stdout,nullptr,_IOFBF,1024*1024);
    while((rc=kseq_read(seq))>=0){name=seq->name.s;auto it=all.find(name);check(it!=all.end()&&!it->second,"Unexpected/duplicate FASTQ ID: "+name);it->second=true;
        check(seq->seq.l==seq->qual.l&&seq->seq.l>0,"Invalid FASTQ qualities");++nr;nb+=seq->seq.l;
        if(old.count(name)){++nr30;nb30+=seq->seq.l;}
        else{++nrd;nbd+=seq->seq.l;std::string record="@"+name+"\n";record.append(seq->seq.s,seq->seq.l);record+="\n+\n";record.append(seq->qual.s,seq->qual.l);record+='\n';check(fwrite(record.data(),1,record.size(),stdout)==record.size(),"FASTQ output failure");}
    }
    check(rc==-1,"Truncated or malformed FASTQ");for(const auto& v:all)check(v.second,"Missing source FASTQ read");
    check(nr==s50.at("kept_reads")&&nb==s50.at("kept_bases")&&nr30==s30.at("kept_reads")&&nb30==s30.at("kept_bases"),"Nested read/base accounting mismatch");
    check(fflush(stdout)==0,"FASTQ flush failed");kseq_destroy(seq);check(gzclose(fq)==Z_OK,"FASTQ gzip close failure");
    std::ofstream audit(a.at("--audit"));audit<<"metric\tvalue\ninput_reads\t"<<nr<<"\ninput_bases\t"<<nb<<"\nreused30_reads\t"<<nr30<<"\nreused30_bases\t"<<nb30<<"\ndelta_reads\t"<<nrd<<"\ndelta_bases\t"<<nbd<<'\n';audit.close();check(bool(audit),"Audit write failure");return 0;
}catch(const std::exception& e){std::cerr<<"ERROR: "<<e.what()<<"\n";return 1;}}
