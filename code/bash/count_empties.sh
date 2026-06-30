#!/bin/bash

T=$(printf '\t')
echo "File"$T"Total_Reads"$T"Percent_Empty"

for file in "$1"/*R1.fastq.gz;
  do
    file_name=$(basename $file)
    reads=$(/usr/bin/zgrep '@' $file | wc -l)
    empties=$(/usr/bin/zgrep 'GGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGG' $file | wc -l)
    perc=$(bc <<< "scale=2;$empties/($reads+1)")
    echo $file_name$T$reads$T$perc
  done