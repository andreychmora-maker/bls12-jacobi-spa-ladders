/* ============================================================================
 * Dual-Curve SPA-Resistant Benchmark: BLS12-479+ & BLS12-539+
 * Compares end-to-end scalar multiplication projecting directly to E: y^2=x^3+1:
 *   0) Native C k*P (non-CT)
 *   1) High-Throughput Jacobi P^2 wNAF (your reference: w=5 full, w=2 FCC)
 *   2) RCB (a=0, b=1) Complete CT Ladder        : 18M +  2S / bit (3 coords)
 *   3) Jacobi P^2 CT Ladder (your reference)    : 12M + 11S / bit (3 coords)
 *   4) Jacobi XXYZZR CT Ladder (Hisil extended) : 10M +  9S / bit (6 coords)
 *   5) Jacobi w = x^2 Diff. CT Ladder           :  6M +  6S / bit (2 coords)
 *   6) Jacobi w' = sqrt(3)*x^2 Diff. CT Ladder  :  5M +  6S / bit (2 coords, if (3/p)=1)
 * ============================================================================ */

SetSeed(20261129);

// --- Formatting helpers (Magma-safe: no %f) ---
function Fmt(x, dec)
    rx := RealField()!x;
    if rx lt 0 then return "-" cat Fmt(-rx, dec); end if;
    scale := 10^dec;
    n := Round(rx * scale);
    ip := n div scale;
    fp := n mod scale;
    s_fp := Sprint(fp);
    while #s_fp lt dec do s_fp := "0" cat s_fp; end while;
    return Sprint(ip) cat "." cat s_fp;
end function;

function PadL(s, width)
    while #s lt width do s := " " cat s; end while;
    return s;
end function;

function ScalarBitsFp(k, nbits, Fp)
    raw := Intseq(k, 2);
    bits := [ Fp!0 : i in [1..nbits] ];
    for i := 1 to Minimum(#raw, nbits) do bits[i] := Fp!raw[i]; end for;
    return bits;
end function;

/* ========================================================================
 * A. Your Homogeneous P^2 Extended Jacobi Quartic Library (wNAF & CT Ladder)
 * ======================================================================== */

DedicatedDblJq_Prj := function(a_2_val, PrjPoint)
    X_1 := PrjPoint[1]; Y_1 := PrjPoint[2]; Z_1 := PrjPoint[3];
    A := 2 * Z_1^2;
    B := X_1^2;
    C := Y_1^2;
    E := 2 * X_1 * Y_1;
    F := a_2_val * B;
    G := C - F;
    H := A - G;
    Z_3 := H^2;
    return [E * H, 2 * C * G - Z_3, Z_3];
end function;

UnifiedAddJq_Prj := function(d_val, a_2_val, PrjPoint1, PrjPoint2)
    X_1 := PrjPoint1[1]; Y_1 := PrjPoint1[2]; Z_1 := PrjPoint1[3];
    X_2 := PrjPoint2[1]; Y_2 := PrjPoint2[2]; Z_2 := PrjPoint2[3];
    A := Z_1 * Z_2;
    B := Y_1 * Y_2;
    C := X_1 * X_2;
    D := (X_1 + Y_1) * (X_2 + Y_2) - B - C;
    F := (X_1 * Z_2)^2;
    G := (Z_1 * X_2)^2;
    H := A^2;
    J := C^2;
    K := d_val * J;
    L := H - K;
    M := L^2;
    N := (A + L)^2 - H - M;
    P := (A + C)^2 - H - J;
    return [D * N, 2 * A * (B + a_2_val * C) * (H + K) + 2 * d_val * P * (F + G), 2 * M];
end function;

DedicatedAddJq_Prj := function(d_val, a_2_val, PrjPoint1, PrjPoint2)
    X_1 := PrjPoint1[1]; Y_1 := PrjPoint1[2]; Z_1 := PrjPoint1[3];
    X_2 := PrjPoint2[1]; Y_2 := PrjPoint2[2];
    A := Z_1;
    B := Y_1 * Y_2;
    C := X_1 * X_2;
    D := (X_1 - Y_1) * (X_2 + Y_2) - C + B;
    F := X_1^2;
    G := (Z_1 * X_2)^2;
    return [D * (F - G), (B - a_2_val * C) * (F + G) - 2 * C * (A^2 + d_val * C^2), A * D^2];
end function;

BatchInvert := function(elements)
    n := #elements;
    if n eq 0 then return []; end if;
    if n eq 1 then return [elements[1]^-1]; end if;
    Fp_loc := Parent(elements[1]);
    prods := [Fp_loc!1 : i in [1..n]];
    prods[1] := elements[1];
    for i in [2..n] do prods[i] := prods[i-1] * elements[i]; end for;
    inv := prods[n]^-1;
    invs := [Fp_loc!1 : i in [1..n]];
    for i in [n .. 2 by -1] do
        invs[i] := prods[i-1] * inv;
        inv := inv * elements[i];
    end for;
    invs[1] := inv;
    return invs;
end function;

NAF_w := procedure(~ArrayNAF, Scalar, w)
    Rise2_w   := 2^w;
    Rise2_wP1 := 2^(w + 1);
    Tmp := Scalar;
    while Tmp gt 0 do
        if IsOdd(Tmp) then
            Val := Tmp mod Rise2_wP1;
            if Val ge Rise2_w then Val -:= Rise2_wP1; end if;
            Tmp -:= Val;
        else
            Val := 0;
        end if;
        Append(~ArrayNAF, Val);
        Tmp div:= 2;
    end while;
end procedure;

CreateLookUpTable_wNAF := function(d_val, a_2_val, w, PrjPoint)
    Fp_loc := Parent(PrjPoint[1]);
    ZeroPt := [Fp_loc!0, Fp_loc!1, Fp_loc!1];
    Rise2_w := 2^w;
    Table := [ZeroPt : i in [1..Rise2_w]];
    P2 := DedicatedDblJq_Prj(a_2_val, PrjPoint);

    if w eq 2 then
        P3 := UnifiedAddJq_Prj(d_val, a_2_val, PrjPoint, P2);
        if PrjPoint[3] eq Fp_loc!1 then
            Table[1] := PrjPoint;
            zinv3 := P3[3]^-1;
            Table[3] := [P3[1] * zinv3, P3[2] * zinv3, Fp_loc!1];
        else
            invs := BatchInvert([PrjPoint[3], P3[3]]);
            Table[1] := [PrjPoint[1] * invs[1], PrjPoint[2] * invs[1], Fp_loc!1];
            Table[3] := [P3[1] * invs[2], P3[2] * invs[2], Fp_loc!1];
        end if;
        return Table;
    end if;

    if PrjPoint[3] eq Fp_loc!1 then
        Table[1] := PrjPoint;
        Zinv2 := P2[3]^-1;
        P2_norm := [P2[1] * Zinv2, P2[2] * Zinv2, Fp_loc!1];
    else
        invs12 := BatchInvert([PrjPoint[3], P2[3]]);
        Table[1] := [PrjPoint[1] * invs12[1], PrjPoint[2] * invs12[1], Fp_loc!1];
        P2_norm  := [P2[1] * invs12[2], P2[2] * invs12[2], Fp_loc!1];
    end if;

    proj_Z := []; idx_map := [];
    for i in [3 .. Rise2_w - 1 by 2] do
        P_next := DedicatedAddJq_Prj(d_val, a_2_val, Table[i-2], P2_norm);
        Table[i] := P_next;
        Append(~proj_Z, P_next[3]);
        Append(~idx_map, i);
    end for;
    if #proj_Z gt 0 then
        Z_invs := BatchInvert(proj_Z);
        for k in [1..#idx_map] do
            i := idx_map[k];
            Table[i] := [Table[i][1] * Z_invs[k], Table[i][2] * Z_invs[k], Fp_loc!1];
        end for;
    end if;
    return Table;
end function;

function J2E_P2(PJ)
    X := PJ[1]; Y := PJ[2]; Z := PJ[3];
    X2 := X^2; Z2 := Z^2;
    invX3 := (X2 * X)^-1;
    return Z2 * X * invX3 - Parent(X)!1, Y * Z2 * invX3;
end function;

function ScalarMulJqwNAF_ToE(d_val, a_2_val, w, Scalar, PrjPoint)
    Fp_loc := Parent(PrjPoint[1]);
    ArrayNAF := [];
    NAF_w(~ArrayNAF, Scalar, w);
    Table := CreateLookUpTable_wNAF(d_val, a_2_val, w, PrjPoint);
    ResultPoint := [Fp_loc!0, Fp_loc!1, Fp_loc!1];
    started := false;
    for i := #ArrayNAF to 1 by -1 do
        if started then
            ResultPoint := DedicatedDblJq_Prj(a_2_val, ResultPoint);
        end if;
        Val := ArrayNAF[i];
        if Val ne 0 then
            P_add := Val gt 0 select Table[Val] else [-Table[-Val][1], Table[-Val][2], Table[-Val][3]];
            if not started then
                ResultPoint := P_add;
                started := true;
            else
                ResultPoint := DedicatedAddJq_Prj(d_val, a_2_val, ResultPoint, P_add);
            end if;
        end if;
    end for;
    return J2E_P2(ResultPoint);
end function;

function Ladder_JacP2_ToE(d_val, a_2_val, bits, PrjPoint)
    Fp_loc := Parent(PrjPoint[1]);
    R0 := [Fp_loc!0, Fp_loc!1, Fp_loc!1];
    R1 := PrjPoint;
    for i := #bits to 1 by -1 do
        m := bits[i];
        dX := m * (R0[1] - R1[1]); R0[1] -:= dX; R1[1] +:= dX;
        dY := m * (R0[2] - R1[2]); R0[2] -:= dY; R1[2] +:= dY;
        dZ := m * (R0[3] - R1[3]); R0[3] -:= dZ; R1[3] +:= dZ;

        R1 := UnifiedAddJq_Prj(d_val, a_2_val, R0, R1);
        R0 := DedicatedDblJq_Prj(a_2_val, R0);

        dX := m * (R0[1] - R1[1]); R0[1] -:= dX; R1[1] +:= dX;
        dY := m * (R0[2] - R1[2]); R0[2] -:= dY; R1[2] +:= dY;
        dZ := m * (R0[3] - R1[3]); R0[3] -:= dZ; R1[3] +:= dZ;
    end for;
    return J2E_P2(R0);
end function;

/* ========================================================================
 * B. RCB (a=0, b=1), XXYZZR, and Differential w / w' Ladders
 * ======================================================================== */

function RCB_Add(X1, Y1, Z1, X2, Y2, Z2)
    t0 := X1 * X2; t1 := Y1 * Y2; t2 := Z1 * Z2;
    t3 := (X1 + Y1) * (X2 + Y2) - t0 - t1;
    t4 := (Y1 + Z1) * (Y2 + Z2) - t1 - t2;
    Y3 := (X1 + Z1) * (X2 + Z2) - t0 - t2;
    t0 := t0 + t0 + t0;
    t2 := t2 + t2 + t2;
    Z3 := t1 + t2;
    t1 := t1 - t2;
    Y3 := Y3 + Y3 + Y3;
    X3 := t3 * t1 - t4 * Y3;
    Y3 := t1 * Z3 + Y3 * t0;
    Z3 := Z3 * t4 + t0 * t3;
    return X3, Y3, Z3;
end function;

function RCB_Dbl(X, Y, Z)
    t0 := Y^2;
    Z3 := t0 + t0; Z3 := Z3 + Z3; Z3 := Z3 + Z3;
    t1 := Y * Z;
    t2 := Z^2; t2 := t2 + t2 + t2;
    X3 := t2 * Z3;
    Y3 := t0 + t2;
    Z3 := t1 * Z3;
    t0 := t0 - (t2 + t2 + t2);
    Y3 := X3 + t0 * Y3;
    X3 := t0 * (X * Y); X3 := X3 + X3;
    return X3, Y3, Z3;
end function;

function Ladder_RCB(bits, xP, yP, Fp)
    X0 := Fp!0; Y0 := Fp!1; Z0 := Fp!0;
    X1 := xP;   Y1 := yP;   Z1 := Fp!1;
    for i := #bits to 1 by -1 do
        b := bits[i];
        d := b * (X1 - X0); X0 +:= d; X1 -:= d;
        d := b * (Y1 - Y0); Y0 +:= d; Y1 -:= d;
        d := b * (Z1 - Z0); Z0 +:= d; Z1 -:= d;
        X1, Y1, Z1 := RCB_Add(X0, Y0, Z0, X1, Y1, Z1);
        X0, Y0, Z0 := RCB_Dbl(X0, Y0, Z0);
        d := b * (X1 - X0); X0 +:= d; X1 -:= d;
        d := b * (Y1 - Y0); Y0 +:= d; Y1 -:= d;
        d := b * (Z1 - Z0); Z0 +:= d; Z1 -:= d;
    end for;
    invZ := Z0^-1;
    return X0 * invZ, Y0 * invZ;
end function;

function XXYZZR_UnifiedAdd(X1, Y1, Z1, XX1, ZZ1, R1, X2, Y2, Z2, XX2, ZZ2, R2)
    E := XX1 * XX2; F := ZZ1 * ZZ2;
    G := (XX1 + ZZ1) * (XX2 + ZZ2) - E - F;
    UV := R1 * R2; YY := Y1 * Y2;
    X3 := (R1 + Y1) * (R2 + Y2) - UV - YY;
    dE := E + E + E;
    YY4 := YY + YY; YY4 := YY4 + YY4;
    UV3 := UV + UV + UV;
    Y3 := (F + dE) * (YY4 - UV3) + (UV3 + UV3) * G;
    Z3 := F - dE; Z3 := Z3 + Z3;
    XX3 := X3^2; ZZ3 := Z3^2;
    R3 := (X3 + Z3)^2 - XX3 - ZZ3;
    return X3, Y3, Z3, XX3, ZZ3, R3;
end function;

function XXYZZR_Dbl(X1, Y1, Z1, XX1, ZZ1, R1)
    A := Y1^2; B := ZZ1^2; C := R1^2;
    B8 := B + B; B8 := B8 + B8; B8 := B8 + B8;
    A4 := A + A; A4 := A4 + A4;
    Z3 := B8 - (C + C + C) - A4;
    X3 := R1 * Y1; X3 := X3 + X3; X3 := X3 + X3;
    ZZ3 := Z3^2;
    Y3 := (A4 + A4) * (B8 - Z3) - ZZ3;
    XX3 := X3^2;
    R3 := (X3 + Z3)^2 - XX3 - ZZ3;
    return X3, Y3, Z3, XX3, ZZ3, R3;
end function;

function Ladder_XXYZZR_ToE(bits, x0, y0, Fp)
    X0 := Fp!0; Y0 := Fp!1; Z0 := Fp!1; XX0 := Fp!0; ZZ0 := Fp!1; R0 := Fp!0;
    X1 := x0;   Y1 := y0;   Z1 := Fp!1; XX1 := x0^2; ZZ1 := Fp!1; R1 := x0 + x0;
    for i := #bits to 1 by -1 do
        b := bits[i];
        d := b * (X1  - X0);  X0  +:= d; X1  -:= d;
        d := b * (Y1  - Y0);  Y0  +:= d; Y1  -:= d;
        d := b * (Z1  - Z0);  Z0  +:= d; Z1  -:= d;
        d := b * (XX1 - XX0); XX0 +:= d; XX1 -:= d;
        d := b * (ZZ1 - ZZ0); ZZ0 +:= d; ZZ1 -:= d;
        d := b * (R1  - R0);  R0  +:= d; R1  -:= d;
        X1, Y1, Z1, XX1, ZZ1, R1 := XXYZZR_UnifiedAdd(X0, Y0, Z0, XX0, ZZ0, R0,
                                                      X1, Y1, Z1, XX1, ZZ1, R1);
        X0, Y0, Z0, XX0, ZZ0, R0 := XXYZZR_Dbl(X0, Y0, Z0, XX0, ZZ0, R0);
        d := b * (X1  - X0);  X0  +:= d; X1  -:= d;
        d := b * (Y1  - Y0);  Y0  +:= d; Y1  -:= d;
        d := b * (Z1  - Z0);  Z0  +:= d; Z1  -:= d;
        d := b * (XX1 - XX0); XX0 +:= d; XX1 -:= d;
        d := b * (ZZ1 - ZZ0); ZZ0 +:= d; ZZ1 -:= d;
        d := b * (R1  - R0);  R0  +:= d; R1  -:= d;
    end for;
    invX3 := (XX0 * X0)^-1;
    return ZZ0 * X0 * invX3 - Fp!1, Y0 * Z0 * invX3;
end function;

function RecoverE_FromW(W1, Z1, W2, Z2, w0, y0_sq, two_x0y0)
    t1 := Z1 - 3 * W1 * w0;
    W1_sq := W1^2; Z1_sq := Z1^2; W1Z1 := W1 * Z1;
    N_xy := W2 * t1^2 - Z2 * (W1Z1 * y0_sq + w0 * (3 * W1_sq - 3 * W1Z1 + Z1_sq));
    c_den := two_x0y0 * Z2;
    invD := (c_den * W1_sq)^-1;
    return (Z1 - W1) * c_den * W1 * invD, N_xy * invD;
end function;

function W_DAdd(W1, Z1, W2, Z2, w0)
    A := W1 * Z2; B := W2 * Z1; C := W1 * W2; D := Z1 * Z2;
    T := D - (C + C + C);
    return (A - B)^2, w0 * T^2;
end function;

function W_Dbl(W1, Z1)
    U := W1^2; V := Z1^2; R := (W1 + Z1)^2 - U - V;
    dU := U + U + U; T := V - dU;
    return R * ((dU + V) + (dU + V) - (R + R + R)), T^2;
end function;

function Ladder_W_ToE(bits, x0, y0, Fp)
    w0 := x0^2; y0_sq := y0^2; two_x0y0 := 2 * x0 * y0;
    W0 := Fp!0; Z0 := Fp!1; W1 := w0; Z1 := Fp!1;
    for i := #bits to 1 by -1 do
        b := bits[i];
        d := b * (W1 - W0); W0 +:= d; W1 -:= d;
        d := b * (Z1 - Z0); Z0 +:= d; Z1 -:= d;
        W1, Z1 := W_DAdd(W0, Z0, W1, Z1, w0);
        W0, Z0 := W_Dbl(W0, Z0);
        d := b * (W1 - W0); W0 +:= d; W1 -:= d;
        d := b * (Z1 - Z0); Z0 +:= d; Z1 -:= d;
    end for;
    return RecoverE_FromW(W0, Z0, W1, Z1, w0, y0_sq, two_x0y0);
end function;

function Wp_DAdd(W1, Z1, W2, Z2, wp0)
    M1 := (W1 + Z1) * (W2 - Z2);
    M2 := (W1 - Z1) * (W2 + Z2);
    return (M2 - M1)^2, wp0 * (M2 + M1)^2;
end function;

function Wp_Dbl(W1, Z1, neg_s3)
    U := W1^2; V := Z1^2; R := (W1 + Z1)^2 - U - V;
    UV := U + V;
    return R * (UV + UV + neg_s3 * R), (V - U)^2;
end function;

function Ladder_Wp_ToE(bits, x0, y0, s3, neg_s3, Fp)
    w0 := x0^2; wp0 := s3 * w0;
    y0_sq := y0^2; two_x0y0 := 2 * x0 * y0;
    W0 := Fp!0; Z0 := Fp!1; W1 := wp0; Z1 := Fp!1;
    for i := #bits to 1 by -1 do
        b := bits[i];
        d := b * (W1 - W0); W0 +:= d; W1 -:= d;
        d := b * (Z1 - Z0); Z0 +:= d; Z1 -:= d;
        W1, Z1 := Wp_DAdd(W0, Z0, W1, Z1, wp0);
        W0, Z0 := Wp_Dbl(W0, Z0, neg_s3);
        d := b * (W1 - W0); W0 +:= d; W1 -:= d;
        d := b * (Z1 - Z0); Z0 +:= d; Z1 -:= d;
    end for;
    return RecoverE_FromW(W0, s3 * Z0, W1, s3 * Z1, w0, y0_sq, two_x0y0);
end function;

function E_To_J_Affine(xE, yE)
    inv1 := (xE + 1)^-1;
    xW := xE + 3 * inv1;
    yW := yE * (xE^2 + 2*xE - 2) * inv1^2;
    invY := yW^-1;
    t := xW - 2;
    return 2 * t * invY, t * (t^2 + 3) * invY^2;
end function;

function Eisog_To_J_Affine(xW, yW)
    invY := yW^-1;
    t := xW - 2;
    return 2 * t * invY, t * (t^2 + 3) * invY^2;
end function;

procedure PrintCycRow(label, avg_cyc, cyc_rcb, cyc_wnaf, cyc_nat)
    s_cyc := PadL(Fmt(avg_cyc / 10^6, 2), 6);
    s_rcb := PadL(Fmt(cyc_rcb / avg_cyc, 2) cat "x", 6);
    s_wnf := PadL(Fmt(avg_cyc / cyc_wnaf, 2) cat "x", 6);
    if cyc_nat gt 0 then
        s_nat := PadL(Fmt(100.0 * avg_cyc / cyc_nat, 1) cat "%", 6);
        printf "%o : %o M cyc | %o vs RCB | %o of wNAF | %o of C k*P\n",
               label, s_cyc, s_rcb, s_wnf, s_nat;
    else
        printf "%o : %o M cyc | %o vs RCB | %o of wNAF\n",
               label, s_cyc, s_rcb, s_wnf;
    end if;
end procedure;

procedure RunDualBenchmark(name, p_val, n_iters)
    Fp := GF(p_val);
    z_approx := Iroot(3 * p_val, 6);
    z_seed := 0;
    for cand in [-z_approx-2 .. -z_approx+2] cat [z_approx-2 .. z_approx+2] do
        if (cand - 1)^2 * (cand^4 - cand^2 + 1) div 3 + cand eq p_val then
            z_seed := cand; break;
        end if;
    end for;
    assert z_seed ne 0;

    r := z_seed^4 - z_seed^2 + 1;
    h := (z_seed - 1)^2 div 3;
    k_fcc := Abs(z_seed - 1);
    d_jq := Fp!3; a_2 := Fp!-3;

    E      := EllipticCurve([Fp!0, Fp!1]);
    E_isog := EllipticCurve([Fp!-15, Fp!22]);
    has_s3, s3 := IsSquare(Fp!3);

    printf "\n===============================================================================\n";
    printf "%o | p: %o-bit (p mod 12 = %o) | q: %o-bit | |z-1|: %o-bit | iters: %o\n",
           name, Ilog2(p_val)+1, p_val mod 12, Ilog2(r)+1, Ilog2(k_fcc)+1, n_iters;
    printf "Legendre (3/p) = %o => UnifiedAdd & w-ladder on J(d=3): %o\n",
           has_s3 select "+1" else "-1",
           has_s3 select "safe on G1 (2 pts at Z=0 outside G1); w'=sqrt(3)*x^2 ENABLED"
                  else   "STRICTLY COMPLETE on all of J(Fp) (zero exceptional denominators)";
    printf "===============================================================================\n";

    // Verified G1 point on E: y^2 = x^3 + 1
    repeat
        P_E := h * Random(E);
    until P_E ne E!0;
    assert r * P_E eq E!0;
    xP := P_E[1]; yP := P_E[2];
    x0, y0 := E_To_J_Affine(xP, yP);
    P0_J := [x0, y0, Fp!1];

    // Full G1 scalar k and half-scalar k_half = k * 2^-1 mod r
    k_full := (r * 314159265) div 1000000000;
    k_half := (k_full * ((r + 1) div 2)) mod r;
    nb_full := Ilog2(r) + 1;
    nb_fcc  := Ilog2(k_fcc) + 1;

    bits_full_E := ScalarBitsFp(k_full, nb_full, Fp);
    bits_full_J := ScalarBitsFp(k_half, nb_full, Fp);
    bits_fcc    := ScalarBitsFp(k_fcc,  nb_fcc,  Fp);

    // Random full-group point on E_isog WITH cofactor to test FCC + 2-isogeny directly into G1
    repeat
        P_isog_rand := Random(E_isog);
    until P_isog_rand ne E_isog!0 and P_isog_rand[2] ne 0;
    x0_r, y0_r := Eisog_To_J_Affine(P_isog_rand[1], P_isog_rand[2]);
    P_rand_J := [x0_r, y0_r, Fp!1];
    P_clr_isog := k_fcc * P_isog_rand;
    inv_d := (P_clr_isog[1] - 2)^-1;
    ref_fcc_cof := E![(P_clr_isog[1] - 3*inv_d)/4, P_clr_isog[2]*(1 + 3*inv_d^2)/8, 1];
    assert r * ref_fcc_cof eq E!0;

    // --- Live-point assertions ---
    ref_full := k_full * P_E;
    rx, ry := ScalarMulJqwNAF_ToE(d_jq, a_2, 5, k_half, P0_J);  assert E![rx, ry, 1] eq ref_full;
    rx, ry := Ladder_RCB(bits_full_E, xP, yP, Fp);              assert E![rx, ry, 1] eq ref_full;
    rx, ry := Ladder_JacP2_ToE(d_jq, a_2, bits_full_J, P0_J);   assert E![rx, ry, 1] eq ref_full;
    rx, ry := Ladder_XXYZZR_ToE(bits_full_J, x0, y0, Fp);       assert E![rx, ry, 1] eq ref_full;
    rx, ry := Ladder_W_ToE(bits_full_J, x0, y0, Fp);            assert E![rx, ry, 1] eq ref_full;
    if has_s3 then
        rx, ry := Ladder_Wp_ToE(bits_full_J, x0, y0, s3, -s3, Fp);
        assert E![rx, ry, 1] eq ref_full;
    end if;

    // FCC assertions on full-group point WITH cofactor
    rx, ry := ScalarMulJqwNAF_ToE(d_jq, a_2, 2, k_fcc, P_rand_J); assert E![rx, ry, 1] eq ref_fcc_cof;
    rx, ry := Ladder_JacP2_ToE(d_jq, a_2, bits_fcc, P_rand_J);    assert E![rx, ry, 1] eq ref_fcc_cof;
    rx, ry := Ladder_XXYZZR_ToE(bits_fcc, x0_r, y0_r, Fp);        assert E![rx, ry, 1] eq ref_fcc_cof;
    rx, ry := Ladder_W_ToE(bits_fcc, x0_r, y0_r, Fp);             assert E![rx, ry, 1] eq ref_fcc_cof;
    if has_s3 then
        rx, ry := Ladder_Wp_ToE(bits_fcc, x0_r, y0_r, s3, -s3, Fp);
        assert E![rx, ry, 1] eq ref_fcc_cof;
    end if;
    printf "[PASS] All G1 full-scalar & full-cofactor FCC->G1 assertions PASSED.\n\n";

    // --- 1. Full G1 Scalar Benchmark ---
    printf "--- Full G1 Scalar (%o-bit) -> Affine Point on E: y^2=x^3+1 ---\n", nb_full;
    t := ClockCycles(); for i := 1 to n_iters do Pt := k_full * P_E; end for;
    c_nat := (ClockCycles() - t) div n_iters;

    t := ClockCycles(); for i := 1 to n_iters do rx, ry := ScalarMulJqwNAF_ToE(d_jq, a_2, 5, k_half, P0_J); end for;
    c_wnaf := (ClockCycles() - t) div n_iters;

    t := ClockCycles(); for i := 1 to n_iters do rx, ry := Ladder_RCB(bits_full_E, xP, yP, Fp); end for;
    c_rcb := (ClockCycles() - t) div n_iters;

    t := ClockCycles(); for i := 1 to n_iters do rx, ry := Ladder_JacP2_ToE(d_jq, a_2, bits_full_J, P0_J); end for;
    c_p2 := (ClockCycles() - t) div n_iters;

    t := ClockCycles(); for i := 1 to n_iters do rx, ry := Ladder_XXYZZR_ToE(bits_full_J, x0, y0, Fp); end for;
    c_ext := (ClockCycles() - t) div n_iters;

    t := ClockCycles(); for i := 1 to n_iters do rx, ry := Ladder_W_ToE(bits_full_J, x0, y0, Fp); end for;
    c_w := (ClockCycles() - t) div n_iters;

    printf "Native C k*P (non-CT)   : %o M cyc\n", PadL(Fmt(c_nat / 10^6, 2), 6);
    PrintCycRow("Jacobi wNAF (w=5,non-CT)", c_wnaf, c_rcb, c_wnaf, c_nat);
    PrintCycRow("RCB (a=0) CT 18M+ 2S    ", c_rcb,  c_rcb, c_wnaf, c_nat);
    PrintCycRow("Jacobi P^2 CT 12M+11S   ", c_p2,   c_rcb, c_wnaf, c_nat);
    PrintCycRow("XXYZZR CT     10M+ 9S   ", c_ext,  c_rcb, c_wnaf, c_nat);
    PrintCycRow("w=x^2 CT diff  6M+ 6S   ", c_w,    c_rcb, c_wnaf, c_nat);
    if has_s3 then
        t := ClockCycles(); for i := 1 to n_iters do rx, ry := Ladder_Wp_ToE(bits_full_J, x0, y0, s3, -s3, Fp); end for;
        c_wp := (ClockCycles() - t) div n_iters;
        PrintCycRow("w'=s3*x^2 CT   5M+ 6S   ", c_wp,   c_rcb, c_wnaf, c_nat);
    end if;

    // --- 2. FCC |z-1| Benchmark (with cofactor clearing + 2-isogeny projection to E) ---
    printf "\n--- Fast Cofactor Clearing |z-1| (%o-bit) + 2-Isogeny Projection to E ---\n", nb_fcc;
    t := ClockCycles(); for i := 1 to n_iters do rx, ry := ScalarMulJqwNAF_ToE(d_jq, a_2, 2, k_fcc, P_rand_J); end for;
    c_wnaf_f := (ClockCycles() - t) div n_iters;

    t := ClockCycles(); for i := 1 to n_iters do rx, ry := Ladder_RCB(bits_fcc, xP, yP, Fp); end for;
    c_rcb_f := (ClockCycles() - t) div n_iters;

    t := ClockCycles(); for i := 1 to n_iters do rx, ry := Ladder_JacP2_ToE(d_jq, a_2, bits_fcc, P_rand_J); end for;
    c_p2_f := (ClockCycles() - t) div n_iters;

    t := ClockCycles(); for i := 1 to n_iters do rx, ry := Ladder_XXYZZR_ToE(bits_fcc, x0_r, y0_r, Fp); end for;
    c_ext_f := (ClockCycles() - t) div n_iters;

    t := ClockCycles(); for i := 1 to n_iters do rx, ry := Ladder_W_ToE(bits_fcc, x0_r, y0_r, Fp); end for;
    c_w_f := (ClockCycles() - t) div n_iters;

    PrintCycRow("Jacobi wNAF (w=2,non-CT)", c_wnaf_f, c_rcb_f, c_wnaf_f, 0);
    PrintCycRow("RCB (a=0) CT 18M+ 2S    ", c_rcb_f,  c_rcb_f, c_wnaf_f, 0);
    PrintCycRow("Jacobi P^2 CT 12M+11S   ", c_p2_f,   c_rcb_f, c_wnaf_f, 0);
    PrintCycRow("XXYZZR CT     10M+ 9S   ", c_ext_f,  c_rcb_f, c_wnaf_f, 0);
    PrintCycRow("w=x^2 CT diff  6M+ 6S   ", c_w_f,    c_rcb_f, c_wnaf_f, 0);
    if has_s3 then
        t := ClockCycles(); for i := 1 to n_iters do rx, ry := Ladder_Wp_ToE(bits_fcc, x0_r, y0_r, s3, -s3, Fp); end for;
        c_wp_f := (ClockCycles() - t) div n_iters;
        PrintCycRow("w'=s3*x^2 CT   5M+ 6S   ", c_wp_f,   c_rcb_f, c_wnaf_f, 0);
    end if;
end procedure;

ITERATIONS := 1000; // Increase to 500..1000 for local publication-grade runs

p_479 := 1040582850105330743815570414239668597581975900197275493095847470017583224665441180782578049215009464174278151947833029365685675660572997417552727;
p_539 := 1199710345211519035416219429741786876319311421933497483626991418658478319088544596915796254702839442454587420641007826572438113715342206999017869775578752368205297;

RunDualBenchmark("BLS12-479+", p_479, ITERATIONS);
RunDualBenchmark("BLS12-539+", p_539, ITERATIONS);
