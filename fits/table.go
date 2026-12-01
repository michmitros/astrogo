package fits

import (
	"fmt"
	"maps"
	"math"
	"slices"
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
	// Data stores table data as map column name -> rows. Null or invalid
	// values are stored as NaN for float or nil otherwise. TSCALn and
	// TZEROn are applied to numeric columns, see ToTable.
	Data map[string][]any
	// Headers contains the raw header cards of the table HDU (a copy).
	Headers Headers
}

// Row is a single table row mapping column name -> value.
type Row map[string]any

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

// Row returns the row at index ix (0-based) as a new Row. It returns nil if ix
// is out of range. Modifying the returned Row does not change the table.
func (t *Table) Row(ix int) Row {
	if ix < 0 || ix >= t.RowCount {
		return nil
	}

	row := make(Row, len(t.Columns))
	for _, col := range t.Columns {
		row[col] = t.Data[col][ix]
	}

	return row
}

// Column returns a copy of the values of the column col. It returns nil if the
// column does not exist.
func (t *Table) Column(col string) []any {
	if _, exist := t.Data[col]; !exist {
		return nil
	}

	vals := make([]any, t.RowCount)
	copy(vals, t.Data[col])

	return vals
}

// ForEachRow calls fn for every row of the table, passing the row and its index.
// It does nothing if fn is nil.
func (t *Table) ForEachRow(fn func(row Row, ix int)) {
	if fn == nil {
		return
	}

	for ix := range t.RowCount {
		fn(t.Row(ix), ix)
	}
}

// Filter removes in place all rows for which predicate returns false. The
// predicate receives the row and its original index. It does nothing if
// predicate is nil.
func (t *Table) Filter(predicate func(row Row, ix int) bool) {
	if predicate == nil {
		return
	}

	filtered := make(map[string][]any, len(t.Columns))
	for _, col := range t.Columns {
		filtered[col] = make([]any, 0, t.RowCount)
	}

	newRowCount := 0
	for ix := 0; ix < t.RowCount; ix++ {
		if !predicate(t.Row(ix), ix) {
			continue
		}

		newRowCount++
		for _, col := range t.Columns {
			filtered[col] = append(filtered[col], t.Data[col][ix])
		}
	}

	t.Data = filtered
	t.RowCount = newRowCount
}

// FilterColumn removes in place all rows for which predicate returns false when
// applied to the value of column and the row index. It does nothing if predicate
// is nil or the column does not exist.
func (t *Table) FilterColumn(column string, predicate func(val any, ix int) bool) {
	if predicate == nil {
		return
	}

	if _, exist := t.Data[column]; !exist {
		return
	}

	filtered := make(map[string][]any, len(t.Columns))
	for _, col := range t.Columns {
		filtered[col] = make([]any, 0, t.RowCount)
	}

	newRowCount := 0
	for ix := range t.RowCount {
		row := t.Row(ix)
		if !predicate(row[column], ix) {
			continue
		}

		newRowCount++
		for _, col := range t.Columns {
			filtered[col] = append(filtered[col], row[col])
		}
	}

	t.Data = filtered
	t.RowCount = newRowCount
}

// Map calls mapFn for every row and stores the values of the row it receives
// back into the table. The row passed to mapFn is modified in place, and the
// value returned by mapFn is ignored. It does nothing if mapFn is nil.
func (t *Table) Map(mapFn func(row Row, ix int) Row) {
	if mapFn == nil {
		return
	}

	for ix := range t.RowCount {
		row := t.Row(ix)

		mapFn(row, ix)

		for _, col := range t.Columns {
			t.Data[col][ix] = row[col]
		}
	}
}

// Sort sorts the table in ascending order as determined by the cmp
// function. This sort is stable. cmp(a, b) should return
// a negative number when a < b, a positive number when a > b
// and zero when a == b or a and b are incomparable in the sense of
// a strict weak ordering.
func (t *Table) Sort(cmp func(a, b Row) int) {
	if cmp == nil {
		return
	}

	rows := make([]Row, t.RowCount)
	for ix := range t.RowCount {
		rows[ix] = t.Row(ix)
	}

	t.applyPermutation(func(ixs []int) {
		slices.SortStableFunc(ixs, func(aIx, bIx int) int {
			return cmp(rows[aIx], rows[bIx])
		})
	})
}

// SortColumn sorts the whole table by single column in ascending
// order as determined by the cmp function. This sort is stable.
// cmp(a, b) should return a negative number when a < b,
// a positive number when a > b and zero when a == b or a and b
// are incomparable in the sense of a strict weak ordering.
func (t *Table) SortColumn(column string, cmp func(a, b any) int) {
	if _, exist := t.Data[column]; !exist || cmp == nil {
		return
	}

	t.applyPermutation(func(ixs []int) {
		slices.SortStableFunc(ixs, func(aIx, bIx int) int {
			return cmp(t.Data[column][aIx], t.Data[column][bIx])
		})
	})
}

// DeleteColumn removes the column from the table. It does nothing if the column
// does not exist.
func (t *Table) DeleteColumn(column string) {
	if _, exist := t.Data[column]; !exist {
		return
	}

	delete(t.Data, column)
	for ix, col := range t.Columns {
		if col == column {
			t.Columns = append(t.Columns[:ix], t.Columns[ix+1:]...)
			return
		}
	}

	if (len(t.Columns)) == 0 {
		t.RowCount = 0
	}
}

// DeleteRow removes the row at index ix (0-based) from the table. It does nothing
// if ix is out of range.
func (t *Table) DeleteRow(ix int) {
	if ix < 0 || ix >= t.RowCount {
		return
	}

	t.RowCount--
	for _, col := range t.Columns {
		t.Data[col] = slices.Delete(t.Data[col], ix, ix+1)
	}
}

// Clone returns a copy of the table. Column names, the column slices and headers
// are copied, so adding, removing or replacing rows and columns in the clone does
// not affect the original. The values themselves are copied shallowly.
func (t *Table) Clone() *Table {
	columns := make([]string, len(t.Columns))
	copy(columns, t.Columns)

	data := make(map[string][]any, len(t.Columns))
	for _, col := range columns {
		vals := make([]any, t.RowCount)
		copy(vals, t.Data[col])

		data[col] = vals
	}

	return &Table{
		Type:     t.Type,
		ExtName:  t.ExtName,
		RowCount: t.RowCount,
		Columns:  columns,
		Data:     data,
		Headers:  maps.Clone(t.Headers),
	}
}

func (t *Table) applyPermutation(permFn func(ixs []int)) {
	ixs := make([]int, t.RowCount)
	for ix := range t.RowCount {
		ixs[ix] = ix
	}

	permFn(ixs)

	sorted := make(map[string][]any, len(t.Columns))
	for _, col := range t.Columns {
		sorted[col] = make([]any, t.RowCount)
	}

	for i, ix := range ixs {
		for _, col := range t.Columns {
			sorted[col][i] = t.Data[col][ix]
		}
	}

	t.Data = sorted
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
