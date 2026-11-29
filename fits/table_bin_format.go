package fits

import (
	"encoding/binary"
	"fmt"
	"math"
	"strconv"
	"strings"
)

// binFormat is a parsed TFORMn of a BINTABLE: rT, rPt(max) or rQt(max), where
// rAw sets strLen to w.
type binFormat struct {
	repeat int
	code   byte
	// elem is the element type of a P or Q column.
	elem byte
	// strLen is the length of one string of an A column, the repeat count by default.
	strLen int
}

// isBinInt reports whether code is an integer BINTABLE format (B, I, J or K).
func isBinInt(code byte) bool {
	switch code {
	case 'B', 'I', 'J', 'K':
		return true
	}

	return false
}

// isBinNumeric reports whether TSCALn and TZEROn apply to the BINTABLE format code.
func isBinNumeric(code byte) bool {
	switch code {
	case 'B', 'I', 'J', 'K', 'E', 'D', 'C', 'M':
		return true
	}

	return false
}

// isBinHeapElem reports whether code may be the element type of a P or Q column.
func isBinHeapElem(code byte) bool {
	switch code {
	case 'L', 'B', 'I', 'J', 'K', 'A', 'E', 'D', 'C', 'M', 'X':
		return true
	}

	return false
}

// parseBinFormat parses rT, rPt(max), rQt(max) and rAw. The repeat count r may be 0.
func parseBinFormat(s string) (binFormat, error) {
	s = strings.TrimSpace(s)
	bad := fmt.Errorf("invalid TFORM %q", s)

	i := 0
	for i < len(s) && s[i] >= '0' && s[i] <= '9' {
		i++
	}

	f := binFormat{repeat: 1}
	if i > 0 {
		var err error
		f.repeat, err = strconv.Atoi(s[:i])
		if err != nil {
			return binFormat{}, bad
		}
	}

	if i == len(s) {
		return binFormat{}, bad
	}

	f.code = s[i]
	i++
	switch f.code {
	case 'L', 'B', 'I', 'J', 'K', 'E', 'D', 'C', 'M', 'X':
		if i != len(s) {
			return binFormat{}, bad
		}
	case 'A':
		f.strLen = f.repeat
		if i < len(s) {
			// Optional string length w of the rAw form.
			w, err := strconv.Atoi(s[i:])
			if !isDigits(s[i:]) || err != nil || w < 1 || (f.repeat > 0 && w > f.repeat) {
				return binFormat{}, bad
			}

			f.strLen = w
		}
	case 'P', 'Q':
		if i == len(s) {
			return binFormat{}, fmt.Errorf("invalid TFORM %q: missing array element type", s)
		}

		f.elem = s[i]
		i++
		if !isBinHeapElem(f.elem) {
			return binFormat{}, fmt.Errorf(
				"invalid TFORM %q: unsupported variable-length element type %q", s, f.elem,
			)
		}

		if i < len(s) {
			// Optional "(maxelem)" suffix; the maximum is not used.
			rest := s[i:]
			if len(rest) < 3 || rest[0] != '(' || rest[len(rest)-1] != ')' ||
				!isDigits(rest[1:len(rest)-1]) {
				return binFormat{}, bad
			}
		}
	default:
		return binFormat{}, fmt.Errorf("unsupported BINTABLE format %q", s)
	}

	return f, nil
}

func binElemSize(code byte) int {
	switch code {
	case 'L', 'B', 'A':
		return 1
	case 'I':
		return 2
	case 'J', 'E':
		return 4
	case 'K', 'D', 'C':
		return 8
	case 'M':
		return 16
	}
	return 0
}

// binColumnWidth returns the number of bytes a column of format f takes in a row.
func binColumnWidth(f binFormat) (int, error) {
	switch f.code {
	case 'X':
		return f.repeat/8 + min(f.repeat%8, 1), nil
	case 'P', 'Q':
		switch {
		case f.repeat == 0:
			return 0, nil
		case f.code == 'P':
			return 8, nil
		}

		return 16, nil
	}

	es := binElemSize(f.code)
	if es == 0 {
		return 0, fmt.Errorf("unsupported BINTABLE format code %q", f.code)
	}

	if f.repeat > math.MaxInt/es {
		return 0, fmt.Errorf("repeat count %d is too large", f.repeat)
	}

	return f.repeat * es, nil
}

func readInt16(b []byte) int16 {
	return int16(binary.BigEndian.Uint16(b))
}

func readInt32(b []byte) int32 {
	return int32(binary.BigEndian.Uint32(b))
}

func readInt64(b []byte) int64 {
	return int64(binary.BigEndian.Uint64(b))
}

func readFloat32(b []byte) float32 {
	return math.Float32frombits(binary.BigEndian.Uint32(b))
}

func readFloat64(b []byte) float64 {
	return math.Float64frombits(binary.BigEndian.Uint64(b))
}

func readComplex64(b []byte) complex64 {
	return complex(readFloat32(b), readFloat32(b[4:]))
}

func readComplex128(b []byte) complex128 {
	return complex(readFloat64(b), readFloat64(b[8:]))
}
