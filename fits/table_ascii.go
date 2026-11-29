package fits

import (
	"fmt"
	"math"
	"strconv"
	"strings"
)

// asciiFormat is a parsed TFORMn of an ASCII table: Aw, Iw, Fw.d, Ew.d or Dw.d.
type asciiFormat struct {
	code  byte
	width int
	// dec is the number of digits of the fraction for F, E and D.
	dec int
}

func toTable(u HDU) (*Table, error) {
	rowWidth, rowCount, nfields, err := tableParams(u)
	if err != nil {
		return nil, err
	}

	pc, err := optionalIntHeader(u.Headers, "PCOUNT", 0)
	if err != nil {
		return nil, err
	}

	if pc != 0 {
		return nil, fmt.Errorf("invalid PCOUNT for TABLE: %d, expected 0", pc)
	}

	t := newTable(u, rowCount, nfields)
	seen := make(map[string]struct{}, nfields)

	type span struct{ start, end int }
	spans := make([]span, 0, nfields)

	for n := 1; n <= nfields; n++ {
		format, ok := u.Headers[fmt.Sprintf("TFORM%d", n)]
		if !ok {
			return nil, fmt.Errorf("column %d: missing TFORM%d", n, n)
		}

		f, err := parseAsciiFormat(format)
		if err != nil {
			return nil, fmt.Errorf("column %d: %w", n, err)
		}

		bcol, err := intHeader(u.Headers, fmt.Sprintf("TBCOL%d", n))
		if err != nil {
			return nil, fmt.Errorf("column %d: %w", n, err)
		}

		if bcol < 1 {
			return nil, fmt.Errorf("column %d: invalid TBCOL%d=%d", n, n, bcol)
		}

		if f.width > rowWidth || bcol-1 > rowWidth-f.width {
			return nil, fmt.Errorf(
				"column %d: TBCOL%d=%d with width %d exceeds row width %d",
				n, n, bcol, f.width, rowWidth,
			)
		}

		cur := span{bcol - 1, bcol - 1 + f.width}
		for i, s := range spans {
			if cur.start < s.end && s.start < cur.end {
				return nil, fmt.Errorf("column %d: field overlaps column %d", n, i+1)
			}
		}

		spans = append(spans, cur)

		var sc scaler
		if f.code != 'A' {
			sc, err = newScaler(u.Headers, n)
			if err != nil {
				return nil, err
			}
		}

		values := asciiColumn(
			u.Data,
			rowWidth,
			rowCount,
			bcol-1,
			f,
			u.Headers[fmt.Sprintf("TNULL%d", n)],
			sc,
		)

		if err := t.add(u.Headers, n, seen, values); err != nil {
			return nil, err
		}
	}

	return t, nil
}

// asciiColumn decodes the f.width-byte fields starting at byte off of every row.
// 'A' fields are stored as string with trailing spaces removed (nil if equal to
// TNULLn). 'I' fields are stored as int64. Blank or invalid fields and fields whose
// trimmed text equals the trimmed nullVal (TNULLn, compared as text) are stored as
// nil. 'F', 'E' and 'D' fields are stored as float64; blank, invalid and null
// fields are stored as NaN. The Fortran 'D' exponent is accepted, and if a field has
// no decimal point its last f.dec digits are the fraction. Numeric values are
// scaled with sc.
func asciiColumn(
	data []byte,
	rowWidth, rowCount, off int,
	f asciiFormat,
	nullVal string,
	sc scaler,
) []any {
	out := make([]any, rowCount)
	null := strings.Trim(nullVal, " ")

	for r := range rowCount {
		start := r*rowWidth + off
		raw := string(data[start : start+f.width])
		text := strings.Trim(raw, " ")
		isNull := null != "" && text == null

		switch f.code {
		case 'A':
			if !isNull {
				out[r] = strings.TrimRight(raw, " ")
			}
		case 'I':
			if isNull {
				continue
			}

			if v, err := strconv.ParseInt(text, 10, 64); err == nil {
				out[r] = sc.int(v)
			}
		default: // 'F', 'E', 'D'
			v, ok := parseAsciiFloat(text, f.dec)
			if !ok || isNull {
				out[r] = math.NaN()
				continue
			}

			out[r] = sc.float(v)
		}
	}

	return out
}
