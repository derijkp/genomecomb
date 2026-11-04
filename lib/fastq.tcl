proc fastq_size {fastq maxsize} {
	if {[file ext $fastq] in ".cram .bam .sam"} {
		# run via sh to avoid "child killed: write on pipe with no readers" from (interrupted) decompression command
		# Passing the values as positional arguments ($1, $2) avoids quoting or injection problems with odd filenames
		# use --verbosity 2 to only give real errors, not warnings
		set out	[exec sh -c {samtools view --verbosity 2 "$1" | head -n "$2" | wc -l} _ $fastq $maxsize]
	} else {
		set maxsize [expr {4*$maxsize}]
		# run via sh to avoid "child killed: write on pipe with no readers" from (interrupted) decompression command
		# Passing the values as positional arguments ($1, $2) avoids quoting or injection problems with odd filenames
		set out [exec sh -c "[gzcat $fastq] \"\$1\" | head -n \"\$2\" | wc -l" _ $fastq $maxsize]
		if {![isint $out]} {
			set out [lindex [split $out \n] 0]
			if {![isint $out]} {
				set out 0
			}
		}
		set out [expr {$out/4}]
	}
	set size [lindex [split $out \n] 0]
}
