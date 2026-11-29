package fits

import (
	"bytes"
	"fmt"
	"math"
	"slices"
	"strconv"
	"strings"
)

// ColumnMeta holds the metadata of a single table column, read from the TTYPEn,
// TFORMn, TUNITn, TDIMn, TSCALn, TZEROn, TNULLn and TBCOLn keywords. Scale and
// Zero are exposed for the caller to apply; column data is returned unscaled.
type ColumnMeta struct {
	Index    int     // 0-based column index
	Name     string  // TTYPEn
	Format   string  // TFORMn
	Unit     string  // TUNITn
	Dim      []int   // TDIMn
	Scale    float64 // TSCALn (default 1.0)
	Zero     float64 // TZEROn (default 0.0)
	NullVal  string  // TNULLn
	AsciiCol int     // TBCOLn (1-based, ASCII tables only; 0 for BINTABLE)
}

// Column is a single column of a Table. The concrete type is always a
// *TypedColumn[T], where T depends on the column format and repeat count.
type Column interface {
	// Meta returns the column metadata.
	Meta() ColumnMeta
	// Len returns the number of rows in the column.
	Len() int
	// GetAny returns the value at the given 0-based row, or nil if the value
	// is undefined (null). It panics if row is out of range.
	GetAny(row int) any
	// Sort returns sorted copy of Column. This sort is not guaranteed
	// to be stable. cmp(a, b) should return a negative number when a < b,
	// a positive number when a > b and zero when a == b or
	// a and b are incomparable in the sense of a strict weak ordering.
	Sort(cmp func(a, b any) int) Column
	// filter keeps only the rows marked true in keep, where n is the number
	// of true values in keep.
	filter(keep []bool, n int)
}

// TypedColumn is a column of values of type T, one value per row. Null marks
// undefined values: when Null is non-nil and Null[row] is true, the value at
// that row is undefined and GetAny returns nil. Null is nil for columns that
// cannot hold undefined values (strings, bit arrays and multi-value columns).
type TypedColumn[T any] struct {
	meta ColumnMeta
	Data []T
	Null []bool
}

// Meta returns the column metadata.
func (c *TypedColumn[T]) Meta() ColumnMeta {
	return c.meta
}

// Len returns the number of rows in the column.
func (c *TypedColumn[T]) Len() int {
	return len(c.Data)
}

// GetAny returns the value at the given 0-based row, or nil if the value is
// undefined (null). It panics if row is out of range.
func (c *TypedColumn[T]) GetAny(row int) any {
	if c.Null != nil && c.Null[row] {
		return nil
	}
	return c.Data[row]
}

// Sort returns sorted copy of Column. This sort is not guaranteed
// to be stable. cmp(a, b) should return a negative number when a < b,
// a positive number when a > b and zero when a == b or
// a and b are incomparable in the sense of a strict weak ordering.
func (c *TypedColumn[T]) Sort(cmp func(a, b any) int) Column {
	if cmp == nil {
		return nil
	}

	n := c.Len()
	perm := make([]int, n)
	for i := range perm {
		perm[i] = i
	}

	slices.SortFunc(perm, func(i, j int) int {
		return cmp(c.GetAny(i), c.GetAny(j))
	})

	out := &TypedColumn[T]{
		meta: c.meta,
		Data: make([]T, n),
	}
	out.meta.Dim = slices.Clone(c.meta.Dim)

	if c.Null != nil {
		out.Null = make([]bool, n)
	}

	for i, p := range perm {
		out.Data[i] = c.Data[p]

		if c.Null != nil {
			out.Null[i] = c.Null[p]
		}
	}

	return out
}

// filter keeps only the rows marked true in keep, where n is the number of
// true values in keep.
func (c *TypedColumn[T]) filter(keep []bool, n int) {
	c.Data = keepRows(c.Data, keep, n)
	if c.Null != nil {
		c.Null = keepRows(c.Null, keep, n)
	}
}

// keepRows returns the elements of s whose index is marked true in keep.
// n is the number of true values in keep and is used to preallocate the result.
func keepRows[E any](s []E, keep []bool, n int) []E {
	out := make([]E, 0, n)
	for r, ok := range keep {
		if ok {
			out = append(out, s[r])
		}
	}

	return out
}

// BitArray holds the value of a BINTABLE bit column ('X' format): BitCount
// bits packed into Bytes, most significant bit of the first byte first.
// Bits beyond BitCount in the last byte are padding and carry no meaning.
type BitArray struct {
	BitCount int
	Bytes    []byte
}

func columnMeta(h Headers, n int) (ColumnMeta, error) {
	key := func(prefix string) string {
		return fmt.Sprintf("%s%d", prefix, n)
	}

	format := h[key("TFORM")]
	if format == "" {
		return ColumnMeta{}, fmt.Errorf("missing TFORM%d", n)
	}

	dim, err := parseDim(h[key("TDIM")])
	if err != nil {
		return ColumnMeta{}, fmt.Errorf("invalid TDIM%d: %w", n, err)
	}

	return ColumnMeta{
		Index:   n - 1,
		Name:    h[key("TTYPE")],
		Format:  format,
		Unit:    h[key("TUNIT")],
		Dim:     dim,
		Scale:   floatHeader(h, key("TSCAL"), 1),
		Zero:    floatHeader(h, key("TZERO"), 0),
		NullVal: h[key("TNULL")],
	}, nil
}

func parseDim(s string) ([]int, error) {
	s = strings.TrimSpace(s)
	if s == "" {
		return nil, nil
	}

	if !strings.HasPrefix(s, "(") || !strings.HasSuffix(s, ")") {
		return nil, fmt.Errorf("%q", s)
	}

	parts := strings.Split(s[1:len(s)-1], ",")
	dim := make([]int, len(parts))
	for i, p := range parts {
		v, err := strconv.Atoi(strings.TrimSpace(p))
		if err != nil || v <= 0 {
			return nil, fmt.Errorf("%q", s)
		}

		dim[i] = v
	}

	return dim, nil
}

func binColumn(
	u HDU,
	meta ColumnMeta,
	rowWidth, rowCount,
	off, repeat int,
	code,
	elem byte,
	heapStart int,
) (Column, error) {
	data := u.Data

	switch code {
	case 'L':
		c := &TypedColumn[bool]{meta: meta, Data: make([]bool, rowCount), Null: make([]bool, rowCount)}

		for r := range rowCount {
			switch b := data[r*rowWidth+off]; b {
			case 'T':
				c.Data[r] = true
			case 'F':
				c.Data[r] = false
			default:
				c.Null[r] = true
			}
		}

		return c, nil
	case 'A':
		c := &TypedColumn[string]{meta: meta, Data: make([]string, rowCount)}

		for r := range rowCount {
			start := r*rowWidth + off
			c.Data[r] = strings.TrimRight(string(data[start:start+repeat]), " ")
		}

		return c, nil
	case 'X':
		nbytes := (repeat + 7) / 8
		c := &TypedColumn[BitArray]{meta: meta, Data: make([]BitArray, rowCount)}

		for r := range rowCount {
			start := r*rowWidth + off
			c.Data[r] = BitArray{BitCount: repeat, Bytes: bytes.Clone(data[start : start+nbytes])}
		}

		return c, nil
	case 'B':
		null, err := intNull(meta)
		if err != nil {
			return nil, err
		}

		return fixedColumn(meta, data, rowWidth, rowCount, off, repeat, 1,
			func(b []byte) uint8 { return b[0] },
			func(v uint8) bool { return null(int64(v)) }), nil
	case 'I':
		null, err := intNull(meta)
		if err != nil {
			return nil, err
		}

		return fixedColumn(meta, data, rowWidth, rowCount, off, repeat, 2,
			readInt16, func(v int16) bool { return null(int64(v)) }), nil
	case 'J':
		null, err := intNull(meta)
		if err != nil {
			return nil, err
		}

		return fixedColumn(meta, data, rowWidth, rowCount, off, repeat, 4,
			readInt32, func(v int32) bool { return null(int64(v)) }), nil
	case 'K':
		null, err := intNull(meta)
		if err != nil {
			return nil, err
		}

		return fixedColumn(meta, data, rowWidth, rowCount, off, repeat, 8,
			readInt64, func(v int64) bool { return null(v) }), nil
	case 'E':
		return fixedColumn(meta, data, rowWidth, rowCount, off, repeat, 4,
			readFloat32, func(v float32) bool { return math.IsNaN(float64(v)) }), nil
	case 'D':
		return fixedColumn(meta, data, rowWidth, rowCount, off, repeat, 8,
			readFloat64, math.IsNaN), nil
	case 'C':
		return fixedColumn(meta, data, rowWidth, rowCount, off, repeat, 8, readComplex64,
			func(v complex64) bool {
				return math.IsNaN(float64(real(v))) || math.IsNaN(float64(imag(v)))
			}), nil
	case 'M':
		return fixedColumn(meta, data, rowWidth, rowCount, off, repeat, 16, readComplex128,
			func(v complex128) bool { return math.IsNaN(real(v)) || math.IsNaN(imag(v)) }), nil
	case 'P', 'Q':
		if repeat != 1 {
			return nil, fmt.Errorf("repeat %d is not supported for %c columns", repeat, code)
		}

		wide := code == 'Q'
		switch elem {
		case 'L':
			return heapColumn(meta, data, rowWidth, rowCount, off, heapStart, wide, 1,
				func(b []byte) bool { return b[0] == 'T' })
		case 'B':
			return heapColumn(meta, data, rowWidth, rowCount, off, heapStart, wide, 1,
				func(b []byte) uint8 { return b[0] })
		case 'I':
			return heapColumn(meta, data, rowWidth, rowCount, off, heapStart, wide, 2, readInt16)
		case 'J':
			return heapColumn(meta, data, rowWidth, rowCount, off, heapStart, wide, 4, readInt32)
		case 'K':
			return heapColumn(meta, data, rowWidth, rowCount, off, heapStart, wide, 8, readInt64)
		case 'E':
			return heapColumn(meta, data, rowWidth, rowCount, off, heapStart, wide, 4, readFloat32)
		case 'D':
			return heapColumn(meta, data, rowWidth, rowCount, off, heapStart, wide, 8, readFloat64)
		default:
			return nil, fmt.Errorf("unsupported variable-length array element type %q", elem)
		}
	}

	return nil, fmt.Errorf("unsupported BINTABLE format code %q", code)
}

func fixedColumn[T any](
	meta ColumnMeta, data []byte, rowWidth, rowCount, off, repeat, elemSize int,
	read func([]byte) T, isNull func(T) bool,
) Column {
	if repeat == 1 {
		c := &TypedColumn[T]{meta: meta, Data: make([]T, rowCount), Null: make([]bool, rowCount)}

		for r := range rowCount {
			v := read(data[r*rowWidth+off:])
			c.Data[r] = v
			c.Null[r] = isNull(v)
		}

		return c
	}

	c := &TypedColumn[[]T]{meta: meta, Data: make([][]T, rowCount)}

	for r := range rowCount {
		row := data[r*rowWidth+off:]
		vals := make([]T, repeat)

		for j := range vals {
			vals[j] = read(row[j*elemSize:])
		}

		c.Data[r] = vals
	}

	return c
}

func heapColumn[T any](
	meta ColumnMeta, data []byte, rowWidth, rowCount, off, heapStart int,
	wide bool, elemSize int, read func([]byte) T,
) (Column, error) {
	heapLen := int64(len(data) - heapStart)
	c := &TypedColumn[[]T]{meta: meta, Data: make([][]T, rowCount)}

	for r := range rowCount {
		desc := data[r*rowWidth+off:]

		var count, offset int64
		if wide {
			count = readInt64(desc)
			offset = readInt64(desc[8:])
		} else {
			count = int64(readInt32(desc))
			offset = int64(readInt32(desc[4:]))
		}

		if count < 0 || offset < 0 || count > heapLen || offset > heapLen ||
			count*int64(elemSize) > heapLen-offset {
			return nil, fmt.Errorf(
				"row %d: array descriptor (count=%d, offset=%d) out of heap bounds",
				r, count, offset,
			)
		}

		vals := make([]T, count)
		start := heapStart + int(offset)
		for j := range vals {
			vals[j] = read(data[start+j*elemSize:])
		}

		c.Data[r] = vals
	}

	return c, nil
}
