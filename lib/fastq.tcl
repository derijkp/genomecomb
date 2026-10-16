proc fastq_size {fastq maxsize} {
	if {[file ext $fastq] in ".cram .bam"} {
		catch {
			exec samtools view $fastq | head -$maxsize | wc -l
		} out
	} else {
		catch {
			exec gzcat $fastq | head -$maxsize | wc -l
		} out
		set out [expr {$out/4}]
	}
	set size [lindex [split $out \n] 0]
}
