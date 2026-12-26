// Subset an already-reassigned BAM. Retain every mapped placement on a target
// and records whose mapped mate is there, so G1 can audit cross-contig pairs.
#include <htslib/faidx.h>
#include <htslib/sam.h>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <vector>

int main(int argc, char** argv) try {
    if (argc != 4) throw std::runtime_error("usage: target_placements target.fa assigned.bam target.bam");
    std::unique_ptr<faidx_t,decltype(&fai_destroy)> target(fai_load(argv[1]),fai_destroy);
    std::unique_ptr<samFile,decltype(&hts_close)> input(sam_open(argv[2],"rb"),hts_close);
    if (!target || !input || !faidx_nseq(target.get())) throw std::runtime_error("invalid input");
    std::unique_ptr<sam_hdr_t,decltype(&sam_hdr_destroy)> header(sam_hdr_read(input.get()),sam_hdr_destroy);
    if (!header) throw std::runtime_error("invalid header");
    std::vector<bool> selected(sam_hdr_nref(header.get()));
    for (int i=0; i<faidx_nseq(target.get()); ++i) {
        const char* name=faidx_iseq(target.get(),i);
        int tid=sam_hdr_name2tid(header.get(),name);
        if (tid<0) continue;  // fragem omits unobserved references from its dictionary
        if (sam_hdr_tid2len(header.get(),tid)!=faidx_seq_len(target.get(),name))
            throw std::runtime_error("target length mismatch");
        selected.at(tid)=true;
    }
    std::unique_ptr<samFile,decltype(&hts_close)> output(sam_open(argv[3],"wb"),hts_close);
    if (!output || sam_hdr_write(output.get(),header.get())<0) throw std::runtime_error("writing header");
    std::unique_ptr<bam1_t,decltype(&bam_destroy1)> record(bam_init1(),bam_destroy1);
    if (!record) throw std::bad_alloc();
    uint64_t all=0, on_target=0, partners=0;
    int status;
    while ((status=sam_read1(input.get(),header.get(),record.get()))>=0) {
        ++all;
        const auto& c=record->core;
        bool here=!(c.flag&BAM_FUNMAP) && selected.at(c.tid);
        bool mate=(c.flag&BAM_FPAIRED) && !(c.flag&BAM_FMUNMAP) && c.mtid>=0 && selected.at(c.mtid);
        if (!here && !mate) continue;
        if (here) ++on_target; else ++partners;
        if (sam_write1(output.get(),header.get(),record.get())<0) throw std::runtime_error("BAM write failed");
    }
    if (status != -1 || hts_close(output.release())<0) throw std::runtime_error("BAM I/O failed");
    std::cout << "input_records\ttarget_records\textra_mate_records\n" << all << '\t' << on_target << '\t' << partners << '\n';
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
