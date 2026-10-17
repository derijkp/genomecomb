proc fastq_size {fastq maxsize} {
	if {[file ext $fastq] in ".cram .bam .sam"} {
		set out	[exec samtools view $fastq | head -$maxsize | wc -l]
	} else {
		set maxsize [expr {4*$maxsize}]
		# run via sh to avoid "child killed: write on pipe with no readers" from (interrupted) decompression command
		# Passing the values as positional arguments ($1, $2) avoids quoting or injection problems with odd filenames
		set out [exec sh -c "[gzcat $fastq] \"\$1\" | head -n \"\$2\" | wc -l" _ $fastq $maxsize]
		set out [expr {$out/4}]
	}
	set size [lindex [split $out \n] 0]
}
