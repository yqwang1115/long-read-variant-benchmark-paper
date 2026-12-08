// Expand ordinary M CIGAR blocks using MD; coordinates remain unchanged.
// This changes only the in-memory counting representation, not the source BAM.
std::vector<uint32_t> eqx_cigar(bam1_t* aln) {
    const uint32_t* old = bam_get_cigar(aln);
    bool has_m = false;
    Int ref_span = 0, indels = 0;
    for (uint32_t k=0; k<aln->core.n_cigar; ++k) {
        int op=bam_cigar_op(old[k]); Int n=bam_cigar_oplen(old[k]);
        has_m |= op==BAM_CMATCH;
        if (op==BAM_CREF_SKIP) throw std::runtime_error("Spliced CIGAR unsupported");
        if (bam_cigar_type(op)&2) ref_span += n;
        if (op==BAM_CINS || op==BAM_CDEL) indels += n;
    }
    if (!has_m) return std::vector<uint32_t>(old, old+aln->core.n_cigar);
    uint8_t* aux=bam_aux_get(aln,"MD");
    if (!aux || *aux!='Z') throw std::runtime_error("M CIGAR requires MD tag");
    const char* md=bam_aux2Z(aux);
    Int pos=aln->core.pos;
    std::vector<Int> mismatch;
    while (*md) {
        if (*md>='0' && *md<='9') {
            Int n=0; while (*md>='0' && *md<='9') n=n*10+(*md++-'0');
            pos+=n;
        } else if (*md=='^') {
            ++md; Int n=0;
            while ((*md>='A' && *md<='Z') || (*md>='a' && *md<='z')) { ++n; ++md; }
            if (!n) throw std::runtime_error("Empty MD deletion");
            pos+=n;
        } else if ((*md>='A' && *md<='Z') || (*md>='a' && *md<='z')) {
            mismatch.push_back(pos++); ++md;
        } else throw std::runtime_error("Invalid MD tag");
    }
    if (pos!=aln->core.pos+ref_span) throw std::runtime_error("MD/CIGAR reference span disagreement");
    uint8_t* nm=bam_aux_get(aln,"NM");
    if (nm && bam_aux2i(nm)!=Int(mismatch.size())+indels)
        throw std::runtime_error("MD/CIGAR/NM mismatch: "+std::string(bam_get_qname(aln)));
    std::vector<uint32_t> out;
    auto append=[&](Int n,int op) {
        if (n<=0) return;
        if (!out.empty() && bam_cigar_op(out.back())==op)
            out.back()=bam_cigar_gen(bam_cigar_oplen(out.back())+n,op);
        else out.push_back(bam_cigar_gen(n,op));
    };
    pos=aln->core.pos; size_t j=0;
    for (uint32_t k=0; k<aln->core.n_cigar; ++k) {
        int op=bam_cigar_op(old[k]); Int n=bam_cigar_oplen(old[k]);
        if (op==BAM_CMATCH) {
            Int end=pos+n;
            while (j<mismatch.size() && mismatch[j]<end) {
                if (mismatch[j]<pos) throw std::runtime_error("MD mismatch falls outside aligned query");
                append(mismatch[j]-pos,BAM_CEQUAL); append(1,BAM_CDIFF);
                pos=mismatch[j++]+1;
            }
            append(end-pos,BAM_CEQUAL); pos=end;
        } else {
            // Preserve original indel segments for the <=50 bp policy.
            out.push_back(old[k]);
            if (bam_cigar_type(op)&2) pos+=n;
        }
    }
    if (j!=mismatch.size()) throw std::runtime_error("Unconsumed MD mismatch");
    return out;
}
