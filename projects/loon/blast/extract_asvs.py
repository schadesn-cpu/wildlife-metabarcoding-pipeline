ids=set(l.strip() for l in open("he_asv_ids.txt"))
out=open("he_asvs.fasta","w")
sid=None; buf=[]; keep=0; total=0
def flush():
    global keep
    if sid and sid in ids:
        out.write(">"+sid+"\n"+"".join(buf)+"\n"); keep+=1
for line in open("/tmp/rs18correct/dna-sequences.fasta"):
    line=line.rstrip()
    if line.startswith(">"):
        flush(); sid=line[1:].split()[0]; buf=[]; total+=1
    else:
        buf.append(line)
flush(); out.close()
print("rep-seqs total:",total,"| target IDs:",len(ids),"| matched & written:",keep)
