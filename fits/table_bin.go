package fits

import (
	"fmt"
	"math"
)

// toBinTable parses a BINTABLE extension HDU into a Table. Values are stored as:
// L -> bool ('T'/'F', nil otherwise), B/I/J/K -> int64 (nil if equal to TNULLn),
// E/D -> float64, C/M -> complex128, A -> string cut at the first NUL and without
// trailing spaces ([]any of strings for the rAw form with several strings),
// X -> BitArray. Columns with repeat count != 1 and P/Q columns store []any whose
// elements follow the same rules (a P/Q column of A elements stores a string and of
// X elements a BitArray). Variable-length P/Q values are read from the heap that
// follows the table rows. TSCALn and TZEROn are applied as described in ToTable.
func toBinTable(u HDU) (*Table, error) {
	rowWidth, rowCount, nfields, err := tableParams(u)
	if err != nil {
		return nil, err
	}

	pcount, err := optionalIntHeader(u.Headers, "PCOUNT", 0)
	if err != nil {
		return nil, err
	}

	rowBytes := rowWidth * rowCount
	if pcount < 0 || pcount > math.MaxInt-rowBytes {
		return nil, fmt.Errorf("invalid PCOUNT for BINTABLE: %d", pcount)
	}

	// The special data area follows the rows and holds PCOUNT bytes; the heap starts at THEAP within it.
	heapEnd := rowBytes + pcount
	if heapEnd > len(u.Data) {
		return nil, fmt.Errorf(
			"heap too short: special data area ends at byte %d, have %d bytes",
			heapEnd, len(u.Data),
		)
	}

	// THEAP is only relevant, and so only validated, if there is a variable-length column.
	heapStart := rowBytes
	heapChecked := false
	checkHeap := func() (err error) {
		if heapChecked {
			return nil
		}

		heapChecked = true

		heapStart, err = binHeapStart(u.Headers, rowBytes)
		if err != nil {
			return err
		}

		if heapStart < rowBytes || heapStart > heapEnd {
			return fmt.Errorf(
				"invalid THEAP: %d, expected between %d and %d",
				heapStart, rowBytes, heapEnd,
			)
		}

		return nil
	}

	t := newTable(u, rowCount, nfields)
	seen := make(map[string]struct{}, nfields)
	off := 0
	for n := 1; n <= nfields; n++ {
		format, ok := u.Headers[fmt.Sprintf("TFORM%d", n)]
		if !ok {
			return nil, fmt.Errorf("column %d: missing TFORM%d", n, n)
		}

		f, err := parseBinFormat(format)
		if err != nil {
			return nil, fmt.Errorf("column %d: %w", n, err)
		}

		variable := f.code == 'P' || f.code == 'Q'
		if variable && f.repeat > 1 {
			return nil, fmt.Errorf(
				"column %d: variable-length TFORM %q must have repeat count 0 or 1",
				n, format,
			)
		}

		width, err := binColumnWidth(f)
		if err != nil {
			return nil, fmt.Errorf("column %d: %w", n, err)
		}

		if width > rowWidth-off {
			return nil, fmt.Errorf(
				"column %d: width %d at byte %d exceeds row width %d",
				n, width, off, rowWidth,
			)
		}

		if err := checkBinDims(u.Headers, n, f, variable); err != nil {
			return nil, err
		}

		dec, err := newBinDecoder(u.Headers, n, f)
		if err != nil {
			return nil, err
		}

		var values []any
		switch {
		case variable && f.repeat == 0:
			values = make([]any, rowCount)
			for r := range values {
				values[r] = emptyHeapValue(f.elem)
			}
		case variable:
			if err := checkHeap(); err != nil {
				return nil, err
			}

			values, err = binHeapColumn(
				u.Data, rowWidth, rowCount, off, f, heapStart, heapEnd, dec,
			)
			if err != nil {
				return nil, fmt.Errorf("column %d: %w", n, err)
			}
		default:
			values = binColumn(u.Data, rowWidth, rowCount, off, width, f, dec)
		}

		if err := t.add(u.Headers, n, seen, values); err != nil {
			return nil, err
		}

		off += width
	}

	return t, nil
}
