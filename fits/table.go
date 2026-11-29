package fits

import (
	"fmt"
	"maps"
	"math"
	"strings"
)

// maxTableFields is the largest TFIELDS value allowed by the FITS standard.
const maxTableFields = 999

// Table is a FITS table extension (ASCII TABLE or BINTABLE).
// Use ToTable to create a Table from a decoded HDU.
type Table struct {
	// Type is the extension type: ExtTable or ExtBinTable.
	Type ExtensionType
	// ExtName is the EXTNAME keyword value, empty if the keyword is absent.
	ExtName string
	// RowCount is the number of rows (NAXIS2).
	RowCount int
	// Columns lists the column names in the order of the table fields.
	Columns []string
	// Data stores table data as map colum name -> rows. Null or invalid
	// values are stored as NaN for float or nil otherwise. TSCALn and
	// TZEROn are applied to numeric columns, see ToTable.
	Data map[string][]any
	// Headers contains the raw header cards of the table HDU (a copy).
	Headers Headers
}

// BitArray holds the value of a BINTABLE bit column ('X' format): BitCount
// bits packed into Bytes, most significant bit of the first byte first.
// Bits beyond BitCount in the last byte are padding and carry no meaning.
type BitArray struct {
	BitCount int
	Bytes    []byte
}

// ToTable parses a TABLE (ASCII) or BINTABLE extension HDU into a Table.
//
// Column names come from TTYPEn (COLn if absent or blank) and must be unique,
// ignoring case.
//
// Scaling: when TSCALn or TZEROn differ from 1 and 0, numeric columns (TABLE
// I/F/E/D, BINTABLE B/I/J/K/E/D/C/M, including the elements of P/Q columns)
// are converted to physical values TZEROn + TSCALn*raw. Integer columns with
// TSCALn=1 and an integer TZEROn (e.g. the unsigned integer convention) stay
// integers: int64, or uint64 if the value does not fit int64 (all values are
// uint64 if TZEROn is above MaxInt64, as for unsigned 64-bit columns). Otherwise
// the values are float64 (complex128 for C/M, where TZEROn shifts the real part).
// Null values (TNULLn) are detected on the raw value and are never scaled.
// Columns of type A, L and X are not scaled.
func ToTable(u HDU) (*Table, error) {
	switch u.Extension() {
	case ExtTable:
		return toTable(u)
	case ExtBinTable:
		return toBinTable(u)
	default:
		return nil, fmt.Errorf(
			"hdu is not a table: expected TABLE or BINTABLE, got XTENSION=%s",
			u.Extension(),
		)
	}
}

// add stores the values of the n-th column. The name must be unique ignoring case.
func (t *Table) add(h Headers, n int, seen map[string]struct{}, values []any) error {
	name := columnName(h, n)
	key := strings.ToUpper(name)
	if _, dup := seen[key]; dup {
		return fmt.Errorf("column %d: duplicate column name %q", n, name)
	}

	seen[key] = struct{}{}
	t.Columns = append(t.Columns, name)
	t.Data[name] = values

	return nil
}

// columnName returns the TTYPEn value of the n-th column (1-based), or COLn
// if the keyword is absent or blank.
func columnName(h Headers, n int) string {
	if name := strings.TrimSpace(h[fmt.Sprintf("TTYPE%d", n)]); name != "" {
		return name
	}

	return fmt.Sprintf("COL%d", n)
}

// optionalIntHeader returns the integer value of key, or def if the keyword is
// absent. A present keyword that is not an integer is an error.
func optionalIntHeader(h Headers, key string, def int) (int, error) {
	if _, ok := h[key]; !ok {
		return def, nil
	}

	return intHeader(h, key)
}

// tableParams validates the keywords shared by TABLE and BINTABLE extensions and
// returns the row width (NAXIS1), row count (NAXIS2) and number of fields (TFIELDS).
func tableParams(u HDU) (rowWidth, rowCount, nfields int, err error) {
	if naxis := u.Naxis(); naxis != 2 {
		return 0, 0, 0, fmt.Errorf("expected NAXIS=2 for a table, got %d", naxis)
	}

	if bitpix := u.Bitpix(); bitpix != 8 {
		return 0, 0, 0, fmt.Errorf("expected BITPIX=8 for a table, got %d", bitpix)
	}

	var gcount int
	gcount, err = optionalIntHeader(u.Headers, "GCOUNT", 1)
	if err != nil {
		return
	}

	if gcount != 1 {
		err = fmt.Errorf("invalid GCOUNT: %d, expected 1", gcount)
		return
	}

	rowWidth, err = intHeader(u.Headers, "NAXIS1")
	if err != nil {
		return
	}

	if rowWidth < 0 {
		err = fmt.Errorf("invalid NAXIS1: %d", rowWidth)
		return
	}

	rowCount, err = intHeader(u.Headers, "NAXIS2")
	if err != nil {
		return
	}

	if rowCount < 0 {
		err = fmt.Errorf("invalid NAXIS2: %d", rowCount)
		return
	}

	nfields, err = intHeader(u.Headers, "TFIELDS")
	if err != nil {
		return
	}

	if nfields < 0 || nfields > maxTableFields {
		err = fmt.Errorf("invalid TFIELDS: %d", nfields)
		return
	}

	if rowCount > 0 && rowWidth > math.MaxInt/rowCount {
		err = fmt.Errorf("table too large: NAXIS1=%d, NAXIS2=%d", rowWidth, rowCount)
		return
	}

	if len(u.Data) < rowWidth*rowCount {
		err = fmt.Errorf("data too short: have %d bytes, need %d", len(u.Data), rowWidth*rowCount)
		return
	}

	return
}

// newTable returns an empty Table with the metadata of the HDU u.
func newTable(u HDU, rowCount, nfields int) *Table {
	return &Table{
		Type:     u.Extension(),
		ExtName:  u.ExtName(),
		RowCount: rowCount,
		Columns:  make([]string, 0, nfields),
		Data:     make(map[string][]any, nfields),
		Headers:  maps.Clone(u.Headers),
	}
}
