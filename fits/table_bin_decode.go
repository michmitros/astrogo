package fits

import (
	"bytes"
	"fmt"
	"strings"
)

// BitArray holds the value of a BINTABLE bit column ('X' format): BitCount
// bits packed into Bytes, most significant bit of the first byte first.
// Bits beyond BitCount in the last byte are padding and carry no meaning.
type BitArray struct {
	BitCount int
	Bytes    []byte
}

// binDecoder holds the per-column TNULLn and scaling used to decode numeric values.
type binDecoder struct {
	hasNull bool
	null    int64
	sc      scaler
}

// binColumn decodes the width-byte cells starting at byte off of every row of a
// fixed-length column.
func binColumn(
	data []byte,
	rowWidth, rowCount, off, width int,
	f binFormat,
	dec binDecoder,
) []any {
	out := make([]any, rowCount)
	for r := range rowCount {
		start := r*rowWidth + off
		out[r] = binCell(data[start:start+width], f, dec)
	}

	return out
}

// binCell decodes one fixed-length cell. 'A' gives a string (or []any of strings for
// the rAw form), 'X' gives a BitArray, otherwise a single value is returned for repeat 1
// and a []any of repeat values for any other repeat count.
func binCell(cell []byte, f binFormat, dec binDecoder) any {
	switch f.code {
	case 'A':
		if f.repeat == 0 || f.strLen >= f.repeat {
			return fitsString(cell)
		}

		strs := make([]any, f.repeat/f.strLen)
		for i := range strs {
			strs[i] = fitsString(cell[i*f.strLen : (i+1)*f.strLen])
		}

		return strs
	case 'X':
		return BitArray{BitCount: f.repeat, Bytes: bytes.Clone(cell)}
	}

	if f.repeat == 1 {
		return dec.value(cell, f.code)
	}

	es := binElemSize(f.code)
	vals := make([]any, f.repeat)
	for i := range vals {
		vals[i] = dec.value(cell[i*es:(i+1)*es], f.code)
	}

	return vals
}

// fitsString converts a character field: the string ends at the first NUL
// and trailing spaces are removed.
func fitsString(b []byte) string {
	if i := bytes.IndexByte(b, 0); i >= 0 {
		b = b[:i]
	}

	return strings.TrimRight(string(b), " ")
}

// emptyHeapValue is the value of a P/Q cell without elements.
func emptyHeapValue(elem byte) any {
	switch elem {
	case 'A':
		return ""
	case 'X':
		return BitArray{Bytes: []byte{}}
	}

	return []any{}
}

// binHeapColumn decodes a P or Q variable-length column. Each row holds a descriptor:
// the element count and the byte offset of the elements from the start of the heap.
// The elements, of type f.elem, must lie within the heap [heapStart, heapEnd).
// For 'X' elements the count is the number of bits.
func binHeapColumn(
	data []byte,
	rowWidth, rowCount, off int,
	f binFormat,
	heapStart, heapEnd int,
	dec binDecoder,
) ([]any, error) {
	if !isBinHeapElem(f.elem) {
		return nil, fmt.Errorf("unsupported variable-length element type %q", f.elem)
	}

	es := int64(binElemSize(f.elem))
	heapLen := int64(heapEnd - heapStart)
	out := make([]any, rowCount)
	for r := range rowCount {
		cell := data[r*rowWidth+off:]

		var count, offset int64
		if f.code == 'P' {
			count, offset = int64(readInt32(cell)), int64(readInt32(cell[4:]))
		} else {
			count, offset = readInt64(cell), readInt64(cell[8:])
		}

		if count < 0 || offset < 0 {
			return nil, fmt.Errorf(
				"row %d: invalid heap descriptor (count=%d, offset=%d)",
				r, count, offset,
			)
		}

		if count == 0 {
			out[r] = emptyHeapValue(f.elem)
			continue
		}

		// The size of the elements in bytes; an X element count is a number of bits.
		avail := heapLen - offset
		fits := offset <= heapLen
		var nbytes int64
		if f.elem == 'X' {
			nbytes = count/8 + min(count%8, 1)
			fits = fits && nbytes <= avail
		} else {
			fits = fits && count <= avail/es
			nbytes = count * es
		}

		if !fits {
			return nil, fmt.Errorf(
				"row %d: %d elements at heap offset %d exceed heap of %d bytes",
				r, count, offset, heapLen,
			)
		}

		base := heapStart + int(offset)
		raw := data[base : base+int(nbytes)]
		switch f.elem {
		case 'A':
			out[r] = fitsString(raw)
		case 'X':
			out[r] = BitArray{BitCount: int(count), Bytes: bytes.Clone(raw)}
		default:
			vals := make([]any, count)
			for i := range vals {
				vals[i] = dec.value(raw[i*int(es):(i+1)*int(es)], f.elem)
			}

			out[r] = vals
		}
	}

	return out, nil
}

// value decodes one big-endian element of type code. Integer elements equal to the
// null value (when hasNull) and logical elements other than 'T' or 'F' are stored
// as nil. Numeric values are scaled.
func (d binDecoder) value(b []byte, code byte) any {
	switch code {
	case 'L':
		switch b[0] {
		case 'T':
			return true
		case 'F':
			return false
		}

		return nil
	case 'B':
		return d.integer(int64(b[0]))
	case 'I':
		return d.integer(int64(readInt16(b)))
	case 'J':
		return d.integer(int64(readInt32(b)))
	case 'K':
		return d.integer(readInt64(b))
	case 'E':
		return d.sc.float(float64(readFloat32(b)))
	case 'D':
		return d.sc.float(readFloat64(b))
	case 'C':
		return d.sc.complex(complex128(readComplex64(b)))
	case 'M':
		return d.sc.complex(readComplex128(b))
	}

	return nil
}

// integer returns the scaled v, or nil if hasNull is set and v equals the TNULLn value.
func (d binDecoder) integer(v int64) any {
	if d.hasNull && v == d.null {
		return nil
	}

	return d.sc.int(v)
}
