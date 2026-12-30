#!/usr/bin/env bash
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PAPER_DIR="$(cd "$HERE/.." && pwd)"
OUT_DIR="${1:-$PAPER_DIR/results}"
mkdir -p "$OUT_DIR"

SRC="$HERE/wormhole_kink_cert.c"
BIN_O0="$OUT_DIR/wormhole_kink_cert_O0"
BIN_O2="$OUT_DIR/wormhole_kink_cert_O2"
BIN_UB="$OUT_DIR/wormhole_kink_cert_UBSan"
DIS_O0="$OUT_DIR/disasm_O0.txt"
DIS_O2="$OUT_DIR/disasm_O2.txt"
SYM_O0="$OUT_DIR/nm_O0.txt"
SYM_O2="$OUT_DIR/nm_O2.txt"

FLAGS_BASE="-std=c99 -Wall -Wextra -Werror -ffp-contract=off -frounding-math -fno-fast-math -mno-fma -mno-80387 -fno-builtin"

gcc $FLAGS_BASE -O0 "$SRC" -o "$BIN_O0"
gcc $FLAGS_BASE -O2 "$SRC" -o "$BIN_O2"
gcc $FLAGS_BASE -O1 -g -fsanitize=undefined -fno-sanitize-recover=all "$SRC" -o "$BIN_UB"

# Machine-code and symbol audit without error-swallowing (MT-401, MT-423, MT-432)
objdump -d "$BIN_O0" > "$DIS_O0"
objdump -d "$BIN_O2" > "$DIS_O2"
nm -u "$BIN_O0" > "$SYM_O0"
nm -u "$BIN_O2" > "$SYM_O2"

FMA_O0="$(grep -Eic '\bv?fn?m(add|sub)' "$DIS_O0" || [ $? -eq 1 ])"
FMA_O2="$(grep -Eic '\bv?fn?m(add|sub)' "$DIS_O2" || [ $? -eq 1 ])"
SQRT_O0="$(grep -Eic '\bv?sqrt[ps][sd]\b' "$DIS_O0" || [ $? -eq 1 ])"
SQRT_O2="$(grep -Eic '\bv?sqrt[ps][sd]\b' "$DIS_O2" || [ $? -eq 1 ])"
X87_O0="$(grep -Eic '\bf(ld|st|add|sub|mul|div)' "$DIS_O0" || [ $? -eq 1 ])"
X87_O2="$(grep -Eic '\bf(ld|st|add|sub|mul|div)' "$DIS_O2" || [ $? -eq 1 ])"
LIBM_O0="$(grep -Ec '\b(sin|cos|tan|exp|log|sqrt|pow|fma|fesetround)\b' "$SYM_O0" || [ $? -eq 1 ])"
LIBM_O2="$(grep -Ec '\b(sin|cos|tan|exp|log|sqrt|pow|fma|fesetround)\b' "$SYM_O2" || [ $? -eq 1 ])"

if [ "$FMA_O0" -ne 0 ] || [ "$FMA_O2" -ne 0 ]; then
    echo "FAIL: FMA instructions detected (O0=$FMA_O0 O2=$FMA_O2)" >&2
    exit 1
fi
if [ "$SQRT_O0" -ne 0 ] || [ "$SQRT_O2" -ne 0 ]; then
    echo "FAIL: hardware sqrt instructions detected (O0=$SQRT_O0 O2=$SQRT_O2)" >&2
    exit 1
fi
if [ "$X87_O0" -ne 0 ] || [ "$X87_O2" -ne 0 ]; then
    echo "FAIL: x87 instructions detected (O0=$X87_O0 O2=$X87_O2)" >&2
    exit 1
fi
if [ "$LIBM_O0" -ne 0 ] || [ "$LIBM_O2" -ne 0 ]; then
    echo "FAIL: external libm symbols detected (O0=$LIBM_O0 O2=$LIBM_O2)" >&2
    exit 1
fi

"$BIN_O0" --selftest > "$OUT_DIR/c99_O0.txt"
"$BIN_O2" --selftest > "$OUT_DIR/c99_O2.txt"
"$BIN_UB" --selftest > "$OUT_DIR/c99_UBSan.txt"

SHA_O0="$(sha256sum "$OUT_DIR/c99_O0.txt" | awk '{print $1}')"
SHA_O2="$(sha256sum "$OUT_DIR/c99_O2.txt" | awk '{print $1}')"
SHA_UB="$(sha256sum "$OUT_DIR/c99_UBSan.txt" | awk '{print $1}')"

EXPECTED_SHA256="1a24949f5e25187afba71483a7834a0110d9d5eaa02d0cc50afd5dd558f43e81"
if [ "$SHA_O0" != "$SHA_O2" ] || [ "$SHA_O0" != "$SHA_UB" ] || [ "$SHA_O0" != "$EXPECTED_SHA256" ]; then
    echo "FAIL: output mismatch O0=$SHA_O0 O2=$SHA_O2 UBSan=$SHA_UB expected=$EXPECTED_SHA256" >&2
    exit 1
fi
grep -q "^control_pass=1$" "$OUT_DIR/c99_O2.txt" || exit 1
grep -q "^sabotage_1_k0_rejected=1$" "$OUT_DIR/c99_O2.txt" || exit 1

cp "$OUT_DIR/c99_O2.txt" "$OUT_DIR/c99_cert_out.txt"
cat > "$OUT_DIR/audit_cert.txt" <<EOF
compiler=$(gcc --version | head -n 1)
flags=$FLAGS_BASE
libm=none
FMA=0
hwsqrt=0
x87=0
-O0 == -O2 == UBSan (sha256=$SHA_O0)
EOF

rm -f "$BIN_O0" "$BIN_O2" "$BIN_UB" "$DIS_O0" "$DIS_O2" "$SYM_O0" "$SYM_O2" "$OUT_DIR/c99_O0.txt" "$OUT_DIR/c99_O2.txt" "$OUT_DIR/c99_UBSan.txt"
echo "PASS: FMA=0, hwsqrt=0, x87=0, libm=none, -O0 == -O2 == UBSan (sha256=$SHA_O0)"
