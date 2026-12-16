import struct
import numpy as np

MAGICINTS = [
    0, 0, 0, 0, 0, 0, 0, 0, 0, 8, 10, 12, 16, 20, 25, 32, 40, 50, 64,
    80, 101, 128, 161, 203, 256, 322, 406, 512, 645, 812, 1024, 1290,
    1625, 2048, 2580, 3250, 4096, 5160, 6501, 8192, 10321, 13003,
    16384, 20642, 26007, 32768, 41285, 52015, 65536, 82570, 104031,
    131072, 165140, 208063, 262144, 330280, 416127, 524288, 660561,
    832255, 1048576, 1321122, 1664510, 2097152, 2642245, 3329021,
    4194304, 5284491, 6658042, 8388607, 10568983, 13316085, 16777216
]
FIRSTIDX = 9

class BitReader:
    def __init__(self, buf):
        self.buf = buf
        self.idx = 0
        self.cnt = 0
        self.lastbyte = 0

    def receivebits(self, num_of_bits):
        mask = (1 << num_of_bits) - 1
        num = 0
        while num_of_bits >= 8:
            self.lastbyte = (self.lastbyte << 8) | self.buf[self.idx]
            self.idx += 1
            num |= (self.lastbyte >> self.cnt) << (num_of_bits - 8)
            num_of_bits -= 8
        if num_of_bits > 0:
            if self.cnt < num_of_bits:
                self.cnt += 8
                self.lastbyte = (self.lastbyte << 8) | self.buf[self.idx]
                self.idx += 1
            self.cnt -= num_of_bits
            num |= (self.lastbyte >> self.cnt) & ((1 << num_of_bits) - 1)
        return num & mask

    def receiveints(self, num_of_ints, num_of_bits, sizes):
        bytes_arr = [0] * 32
        bytes_arr[1] = bytes_arr[2] = bytes_arr[3] = 0
        num_of_bytes = 0
        while num_of_bits > 8:
            bytes_arr[num_of_bytes] = self.receivebits(8)
            num_of_bytes += 1
            num_of_bits -= 8
        if num_of_bits > 0:
            bytes_arr[num_of_bytes] = self.receivebits(num_of_bits)
            num_of_bytes += 1
        nums = [0] * num_of_ints
        for i in range(num_of_ints - 1, 0, -1):
            num = 0
            for j in range(num_of_bytes - 1, -1, -1):
                num = (num << 8) | bytes_arr[j]
                p = num // sizes[i]
                bytes_arr[j] = p
                num = num - p * sizes[i]
            nums[i] = num
        nums[0] = bytes_arr[0] | (bytes_arr[1] << 8) | (bytes_arr[2] << 16) | (bytes_arr[3] << 24)
        return nums

def sizeofint(size):
    num = 1
    num_of_bits = 0
    while size >= num and num_of_bits < 32:
        num_of_bits += 1
        num <<= 1
    return num_of_bits

def sizeofints(sizes):
    bytes_arr = [1] + [0]*31
    num_of_bytes = 1
    for s in sizes:
        tmp = 0
        for bytecnt in range(num_of_bytes):
            tmp = bytes_arr[bytecnt] * s + tmp
            bytes_arr[bytecnt] = tmp & 0xff
            tmp >>= 8
        while tmp != 0:
            bytes_arr[num_of_bytes] = tmp & 0xff
            num_of_bytes += 1
            tmp >>= 8
    num = 1
    num_of_bits = 0
    num_of_bytes -= 1
    while bytes_arr[num_of_bytes] >= num:
        num_of_bits += 1
        num <<= 1
    return num_of_bits + num_of_bytes * 8

def read_xtc(path):
    frames = []
    with open(path, "rb") as f:
        data = f.read()
    pos = 0
    n = len(data)
    while pos < n:
        magic, natoms, step, time = struct.unpack_from(">iiif", data, pos)
        pos += 16
        assert magic == 1995, f"Bad magic {magic} at {pos-16}"
        box = np.array(struct.unpack_from(">9f", data, pos), dtype=np.float64).reshape(3, 3)
        pos += 36
        lsize, = struct.unpack_from(">i", data, pos)
        pos += 4
        if lsize <= 9:
            coords = np.array(struct.unpack_from(f">{3*lsize}f", data, pos), dtype=np.float64).reshape(lsize, 3)
            pos += 4 * 3 * lsize
        else:
            precision, = struct.unpack_from(">f", data, pos); pos += 4
            minint = struct.unpack_from(">3i", data, pos); pos += 12
            maxint = struct.unpack_from(">3i", data, pos); pos += 12
            smallidx, = struct.unpack_from(">i", data, pos); pos += 4
            nbytes, = struct.unpack_from(">i", data, pos); pos += 4
            pad = (4 - (nbytes % 4)) % 4
            buf = data[pos:pos + nbytes]
            pos += nbytes + pad

            sizeint = [maxint[0]-minint[0]+1, maxint[1]-minint[1]+1, maxint[2]-minint[2]+1]
            if (sizeint[0] | sizeint[1] | sizeint[2]) > 0xffffff:
                bitsizeint = [sizeofint(sizeint[0]), sizeofint(sizeint[1]), sizeofint(sizeint[2])]
                bitsize = 0
            else:
                bitsizeint = [0, 0, 0]
                bitsize = sizeofints(sizeint)

            tmp = smallidx + 8
            maxidx = min(len(MAGICINTS)-1, tmp)
            minidx = maxidx - 8
            tmp = smallidx - 1
            smaller = MAGICINTS[max(FIRSTIDX, tmp)] // 2
            smallnum = MAGICINTS[smallidx] // 2
            sizesmall = [MAGICINTS[smallidx]] * 3
            larger = MAGICINTS[maxidx]

            br = BitReader(buf)
            inv_prec = 1.0 / precision
            coords = np.zeros((lsize, 3), dtype=np.float64)
            i = 0
            run = 0
            prevcoord = [0, 0, 0]
            while i < lsize:
                if bitsize == 0:
                    thiscoord = [br.receivebits(bitsizeint[0]), br.receivebits(bitsizeint[1]), br.receivebits(bitsizeint[2])]
                else:
                    thiscoord = br.receiveints(3, bitsize, sizeint)
                thiscoord[0] += minint[0]
                thiscoord[1] += minint[1]
                thiscoord[2] += minint[2]

                prevcoord[0] = thiscoord[0]
                prevcoord[1] = thiscoord[1]
                prevcoord[2] = thiscoord[2]

                flag = br.receivebits(1)
                is_smaller = 0
                if flag == 1:
                    run = br.receivebits(5)
                    is_smaller = run % 3
                    run -= is_smaller
                    is_smaller -= 1

                if run > 0:
                    for k in range(0, run, 3):
                        thiscoord = br.receiveints(3, smallidx, sizesmall)
                        thiscoord[0] += prevcoord[0] - smallnum
                        thiscoord[1] += prevcoord[1] - smallnum
                        thiscoord[2] += prevcoord[2] - smallnum
                        if k == 0:
                            prevcoord, thiscoord = thiscoord, prevcoord
                            coords[i] = [x * inv_prec for x in prevcoord]
                            i += 1
                        else:
                            prevcoord = thiscoord
                        coords[i] = [x * inv_prec for x in thiscoord]
                        i += 1
                else:
                    coords[i] = [x * inv_prec for x in thiscoord]
                    i += 1

                smallidx += is_smaller
                if is_smaller < 0:
                    smallnum = smaller
                    if smallidx > FIRSTIDX:
                        smaller = MAGICINTS[smallidx - 1] // 2
                    else:
                        smaller = 0
                elif is_smaller > 0:
                    smaller = smallnum
                    smallnum = MAGICINTS[smallidx] // 2
                sizesmall = [MAGICINTS[smallidx]] * 3
        frames.append((step, time, box, coords))
    return frames

if __name__ == "__main__":
    p = r"C:\Users\EL-REDA\.gemini\antigravity\brain\6f4c30ca-5189-4bcc-87b3-c4bf48d8e400\scratch\md_data\all_noPBC (1).xtc"
    frs = read_xtc(p)
    print(f"Read {len(frs)} frames!")
    for idx, (st, tm, bx, cr) in enumerate(frs):
        print(f"  fr {idx:2d}: step={st:8d}, time={tm:7.1f} ps, coord range=[{cr.min():.3f}, {cr.max():.3f}] nm")
