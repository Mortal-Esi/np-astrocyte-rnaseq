"""Recover independently checkable interior FASTQ records without inflating entire files."""
import zlib,re
def recover(data,run):
    # Repack the bitstream at each of eight possible DEFLATE block alignments.
    # A dummy dictionary supports backreferences until 32 KiB of true output
    # have displaced it. Discard more than that amount and validate full records.
    num=int.from_bytes(data,'little')
    record=re.compile(rb'^@'+run.encode()+rb'\.\d+ [^\n]+\n[ACGTN]+\n\+[^\n]*\n[^\n]+\n',re.M)
    for shift in range(8):
        aligned=(num>>shift).to_bytes(len(data),'little')
        for m in re.finditer(rb'[\x04-\x05\x0c-\x0d\x14-\x15\x1c-\x1d\x24-\x25\x2c-\x2d\x34-\x35\x3c-\x3d\x44-\x45\x4c-\x4d\x54-\x55\x5c-\x5d\x64-\x65\x6c-\x6d\x74-\x75\x7c-\x7d\x84-\x85\x8c-\x8d\x94-\x95\x9c-\x9d\xa4-\xa5\xac-\xad\xb4-\xb5\xbc-\xbd\xc4-\xc5\xcc-\xcd\xd4-\xd5\xdc-\xdd\xe4-\xe5\xec-\xed]',aligned[:90000]):
            i=m.start()
            # Test the short header before allocating a large slice.
            try:
                dec=zlib.decompressobj(-15,zdict=b'\0'*32768)
                head=dec.decompress(aligned[i:i+70],2000)
                if dec.unconsumed_tail:continue
                raw=(head+dec.decompress(aligned[i+70:i+130000],160000))[50000:]
            except zlib.error:continue
            if len(record.findall(raw))>=50:return raw
    return b''
