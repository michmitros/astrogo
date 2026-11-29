package fits

import (
	"fmt"
	"strconv"
	"strings"
)

// newBinDecoder builds the decoder of column n. TNULLn and TSCALn/TZEROn apply to
// numeric columns; for P/Q columns to the heap elements, so other columns ignore
// those keywords without validating them.
func newBinDecoder(h Headers, n int, f binFormat) (binDecoder, error) {
	var dec binDecoder
	code := f.code
	if code == 'P' || code == 'Q' {
		code = f.elem
	}

	var err error
	if isBinInt(code) {
		dec.null, dec.hasNull, err = binNull(h, n)
		if err != nil {
			return dec, err
		}
	}

	if isBinNumeric(code) {
		dec.sc, err = newScaler(h, n)
	}

	return dec, err
}

// binHeapStart returns the byte offset of the heap from the start of the table data:
// THEAP if the keyword is present, otherwise NAXIS1*NAXIS2 (rowBytes).
func binHeapStart(h Headers, rowBytes int) (int, error) {
	if _, ok := h["THEAP"]; !ok {
		return rowBytes, nil
	}

	th, err := intHeader(h, "THEAP")
	if err != nil {
		return 0, err
	}

	if th < 0 {
		return 0, fmt.Errorf("invalid THEAP: %d", th)
	}

	return th, nil
}

// binNull returns the TNULLn value of column n. ok is false if the keyword is absent.
// A present but non-integer TNULLn is an error.
func binNull(h Headers, n int) (null int64, ok bool, err error) {
	raw, present := h[fmt.Sprintf("TNULL%d", n)]
	if !present {
		return 0, false, nil
	}

	null, err = strconv.ParseInt(strings.TrimSpace(raw), 10, 64)
	if err != nil {
		return 0, false, fmt.Errorf(
			"column %d: invalid TNULL%d %q",
			n, n, raw,
		)
	}

	return null, true, nil
}

// checkBinDims validates the TDIMn keyword of column n. For fixed-length columns the
// dimensions must multiply to the repeat count (the number of characters for A columns).
// The shape of a variable-length column is per row, so only its syntax is checked.
func checkBinDims(h Headers, n int, f binFormat, variable bool) error {
	raw, ok := h[fmt.Sprintf("TDIM%d", n)]
	if !ok {
		return nil
	}

	s := strings.TrimSpace(raw)
	if len(s) < 3 || s[0] != '(' || s[len(s)-1] != ')' {
		return fmt.Errorf("column %d: invalid TDIM%d %q", n, n, raw)
	}

	// For A columns the dimensions count characters, also for the rAw form.
	elems := f.repeat

	prod := 1
	for _, p := range strings.Split(s[1:len(s)-1], ",") {
		d, err := strconv.Atoi(strings.TrimSpace(p))
		if err != nil || d <= 0 {
			return fmt.Errorf("column %d: invalid TDIM%d %q", n, n, raw)
		}

		// Once the product exceeds elems it stays above elems, so it cannot overflow.
		if prod > elems/d {
			prod = elems + 1
		} else {
			prod *= d
		}
	}

	if !variable && prod != elems {
		return fmt.Errorf(
			"column %d: TDIM%d %q does not match element count %d",
			n, n, raw, elems,
		)
	}

	return nil
}
