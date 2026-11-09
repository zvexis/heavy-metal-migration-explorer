"""ASCII writers for HYDRUS-1D 4.08 input files (``Pcp_File_Version=4`` only).

Every block layout below was cross-verified against three independent
sources before implementation: (1) the certified reference workspace
``verification/ws_r1`` (a phydrus-written, engine-accepted single-solute
project), (2) the engine Fortran source ``engine/src/INPUT.FOR`` (the
authoritative parser -- read order, branch conditions, unit conventions),
and (3) ``engine/doc/HYDRUS1D-4.08.pdf`` (Tables 10.1-10.5, 12.6). All
input is list-directed (free-format); exact column alignment is cosmetic
only, but values must appear in the documented order and count.

CRITICAL: the engine silently misparses pre-4.08 input formats (solute
transport dropped, exit code 0). Every file written here starts with the
literal first line ``Pcp_File_Version=4``.
"""

from __future__ import annotations

from pathlib import Path

from .config import K_BOT_CH_CODES, K_TOP_CH_CODES, E1Config
from .grid import Grid


#: Number of values on one SELECTOR.IN solute-material (``ChPar``) row.
#: ``INPUT.FOR:1337`` reads ``(ChPar(jjj+j,M), j=7,20)`` -- exactly 14 values,
#: positional, with NO leading material-index column (the index ``M`` is only
#: the do-loop variable, INPUT.FOR:1334). Adding or dropping one token shifts
#: every field and silently activates Langmuir sorption via ``nu != 0``
#: (INPUT.FOR:1339); the engine does not complain. Asserted in
#: :func:`write_selector_in` and re-checked against the written file by
#: :func:`e1.checks.check_selector_chpar_shape`.
N_CHPAR_TOKENS = 14

#: 1-based index of the dissolved-phase first-order decay constant on that row.
#: Token 5 is ``ChPar(jjj+11)``, the engine's ``SinkL1``/``GamL``
#: (SOLUTE.FOR:332), which multiplies the water content ``ThW`` in the sink
#: assembly at SOLUTE.FOR:690.
CHPAR_TOKEN_DECAY_DISSOLVED = 5

#: 1-based index of ``ChPar(jjj+20)`` == engine ``Alfa`` == ``Omega``, the
#: mobile/immobile mass-transfer coefficient (SOLUTE.FOR:370, 648, 706).
#: Before 2026-08-12 the configured decay constant was written HERE (ledger D2).
CHPAR_TOKEN_OMEGA = 14


def _f(x: float) -> str:
    """Compact, exact round-trip string for a float (list-directed I/O safe)."""
    return repr(float(x))


def _f_atm(x: float) -> str:
    """Concentration token for an ATMOSPH.IN record: bare ``0`` for exact zero.

    MEASURED, NOT COSMETIC. Every archived ATMOSPH.IN carries the bare
    one-character literal ``0`` in the cTop column -- it came from the old
    hardcoded string ``"0 0.0"`` -- whereas ``_f(0.0)`` returns ``'0.0'``.
    ``scripts/byte_identity_gate.py`` compares BYTES, not values, so reusing
    ``_f`` here rewrites 3650 records x NS solutes in all 30 archived configs
    while changing no number: the gate drops to 60/90 with all 30 ATMOSPH.IN
    differing. A value-level argument ("cTop is 0.0 everywhere, so nothing
    changes") is true and irrelevant.

    Fortran list-directed input accepts an integer-form constant for a REAL
    item, so ``0`` and ``0.0`` are the same datum to the engine
    (TIME.FOR:86-87).

    Note ``x == 0.0`` is also true for ``-0.0``, which therefore emits ``0``.
    Numerically harmless; recorded so it is not a surprise.
    """
    x = float(x)
    return "0" if x == 0.0 else repr(x)


def _bool(x: bool) -> str:
    return "t" if x else "f"


def write_selector_in(cfg: E1Config, grid: Grid, workspace_dir: Path) -> Path:
    """Write SELECTOR.IN (Blocks A, B, C, F) for one E1 scenario.

    Parameters
    ----------
    cfg : E1Config
        Loaded scenario configuration.
    grid : Grid
        Node column built by :func:`e1.grid.build_grid` (used only for
        ``n_nodes``, echoed nowhere in SELECTOR.IN but kept for a future
        consistency assertion hook).
    workspace_dir : Path
        Destination directory (must already exist).

    Returns
    -------
    Path
        Path to the written SELECTOR.IN.
    """
    ns = cfg.n_solutes
    nmat = cfg.n_materials
    bc = cfg.bc
    tm = cfg.time
    sv = cfg.solver
    ph = cfg.physics    # exactly one settable flag, lTort; see config.PHYSICS_DEFAULTS

    lines: list[str] = []
    a = lines.append

    a("Pcp_File_Version=4")
    a("*** BLOCK A: BASIC INFORMATION ***************************************************")
    # BasInf (INPUT.FOR) skips TWO lines here before reading the third as
    # "Hed" (character*72, echoed into output-file headers): verified
    # line-by-line against the certified ws_r1 reference, which has
    # "Created with Pydrus version 0.2.0" (skipped) then "Ogata-Banks
    # benchmark -- R=1" (read as Hed) in exactly these two slots.
    a("E1 templater -- experiments/sm-migration/src/e1 (VILNIUS TECH)")
    a(f"E1 {cfg.scenario_id} -- heavy-metal migration, VILNIUS TECH / D. Paliulis")
    a("LUnit  TUnit  MUnit")
    a("m")
    a("days")
    a("mg")
    a("lWat  lChem  lTemp  lSink  lRoot  lShort  lWDep  lScreen  AtmInf  lEquil  lInverse")
    # All eleven stay hardcoded, INCLUDING lTemp (position 3) and lEquil
    # (position 10), which ledger D8 asks to expose. Neither is a configuration
    # input:
    #   lTemp -- true makes HYDRUS.FOR:268 call TempIn, which reads a Block D
    #     that this writer does not emit, so the engine would parse the solute
    #     block as heat parameters. Its only legal value here is `f`; pinned by
    #     checks.check_selector_isothermal.
    #   lEquil -- INPUT.FOR:1317 sets it .true. unconditionally, then
    #     INPUT.FOR:1321 overrides it from ChPar(3), ChPar(4) and lBact. The
    #     value written here is DISCARDED in both directions, so exposing it
    #     would create an inert key that a check could falsely certify. The
    #     engine-effective value is recomputed instead, by
    #     checks.check_engine_effective_lequil.
    # Only lTort (Block F, below) is genuinely configurable of D8's three.
    # INPUT.FOR:31-32 reads only the first TEN tokens; `lInverse` is written for
    # readability and never consumed. Two-space separators and the `t`/`f`
    # spelling of _bool are both load-bearing for the byte-identity gate.
    a("  ".join([_bool(True), _bool(True), _bool(False), _bool(False), _bool(False),
                  _bool(True), _bool(False), _bool(False), _bool(True), _bool(True),
                  _bool(False)]))
    a("lSnow  lHP1  lMeteo  lVapor  lActRSU  lFlux  lIrrig")
    a("  ".join([_bool(False)] * 7))
    a("NMat  NLay  CosAlfa")
    a(f"{nmat}  {nmat}  1")

    a("*** BLOCK B: WATER FLOW INFORMATION **********************************************")
    a("MaxIt  TolTh  TolH  (maximum number of iterations and tolerances)")
    a(f"{sv['water']['MaxIt']}  {_f(sv['water']['TolTh'])}  {_f(sv['water']['TolH'])}")
    a("TopInf  WLayer  KodTop  lInitW")
    # KodTop=-1 as written; the engine promotes this internally to -4
    # because AtmInf=.true. (INPUT.FOR::BasInf; manual Sec. 10.3 Table 10.2).
    a(f"{_bool(True)} {_bool(bc['top_flow']['lWLayer'])} -1 {_bool(False)}")
    a("BotInf  qGWLF  FreeD  SeepF  KodBot  qDrain  hSeep")
    # Constant Dirichlet head bottom: KodBot=+1 (manual Table 10.1).
    a(f"{_bool(False)} {_bool(False)} {_bool(False)} {_bool(False)} 1 {_bool(False)} 0")
    a("ha  hb  (pressure head interpolation-table bounds; generic numerical setting)")
    a("1e-06 10000.0")
    a("iModel  iHyst")
    a("0 0")
    a("  thr    ths    Alfa     n      Ks      l")
    for m in cfg.materials:
        a(f"{_f(m.theta_r)} {_f(m.theta_s)} {_f(m.alpha_1_per_m)} {_f(m.n_vg)} "
          f"{_f(m.Ks_m_per_d)} {_f(cfg.raw['hydraulic']['mualem_ell'])}")

    a("*** BLOCK C: TIME INFORMATION ****************************************************")
    a("dt  dtMin  dtMax  dMul  dMul2  ItMin  ItMax  MPL")
    print_times = tm["print_times_d"]
    a(f"{_f(tm['dt_init_d'])} {_f(tm['dt_min_d'])} {_f(tm['dt_max_d'])} "
      f"{_f(tm['dMul'])} {_f(tm['dMul2'])} {tm['ItMin']} {tm['ItMax']} {len(print_times)}")
    a("tInit  tMax")
    a(f"{_f(tm['tInit_d'])} {_f(tm['tMax_d'])}")
    a("lPrint  nPrintSteps  tPrintInterval  lEnter")
    a(f"{_bool(True)} 1 {_f(tm['tlevel_print_interval_d'])} {_bool(False)}")
    a("TPrint(1),TPrint(2),...,TPrint(MPL)")
    a(" ".join(_f(x) for x in print_times))

    a("*** BLOCK F: SOLUTE TRANSPORT INFORMATION ****************************************")
    a(" Epsi lUpW lArtD lTDep cTolA cTolR MaxItC PeCr No.Solutes lTort iBacter lFiltr nChPar")
    # 10th value is lTort (read at INPUT.FOR:1296): whether the tortuosity
    # correction is applied to molecular diffusion at all. False makes
    # SOLUTE.FOR:1034-1049 use TauW = TauG = 1. It is the ONE flag of ledger
    # D8's three that is genuinely configurable -- see config.PHYSICS_DEFAULTS
    # for why lTemp and lEquil are not. Distinct from iTort (= lVar, next
    # block), which picks Millington-Quirk vs Moldrup. Substituted in place:
    # one token, same position, single-space separators unchanged.
    a(f"{_f(sv['solute']['Epsi'])} {_bool(sv['solute']['lUpW'])} "
      f"{_bool(sv['solute']['lArtD'])} {_bool(sv['solute']['lTDep'])} "
      f"{_f(sv['solute']['cTolA'])} {_f(sv['solute']['cTolR'])} {sv['solute']['MaxItC']} "
      f"{_f(sv['solute']['PeCr'])} {ns} {_bool(ph['lTort'])} 0 f 16")
    # 6th token is Fortran `lVar`, NOT a second `lTort` (the old header label here
    # was wrong). INPUT.FOR:1301-1307 reads exactly 6 values for Pcp_File_Version=4
    # and does `if(lVar) iTort=1`; INPUT.FOR:1635 documents iTort =0 Millington,
    # =1 Moldrup, default 0 (INPUT.FOR:1676). Writing `t` here silently selected the
    # Moldrup tortuosity model (SOLUTE.FOR:1039-1045) while model_description.tex
    # specifies Millington-Quirk (eq. tort, \cite{mq1961}). Fixed 2026-07-30 to `f`
    # so iTort stays 0 = Millington-Quirk, matching the documented model.
    a("iNonEqul lWatDep lDualNEq lInitM lInitEq lVar lDummy lDummy lDummy lDummy lCFTr")
    a("0 f f f f f f f f f f")
    # MISLABEL, KEPT ON PURPOSE. The 4th column is ChPar(4,M) and it is the
    # IMMOBILE water content, not the mobile one: the engine's own I_CHECK
    # header for this block reads "Mat. Bulk.D. DispL Fraction Immobile WC"
    # (INPUT.FOR FORMAT 150, line 1425), and INPUT.FOR:1323 sets
    # lMobIm(M)=.true. when ChPar(4,M) > 0, i.e. a POSITIVE value switches
    # mobile/immobile transport ON. The string below is part of the archived
    # SELECTOR.IN bytes, so correcting it would break the byte-identity gate for
    # a cosmetic gain; the YAML key `solver.mobile_water_content_fraction`
    # carries the same mislabel in 54 configs that are archival artefacts.
    # Both are documented here instead. Do not repeat the mislabel in new text.
    a(" bulk.d  DisperL  frac  mobile_wc")
    for m in cfg.materials:
        a(f"{_f(m.rho_b_g_per_cm3)} {_f(cfg.dispersivity_L_m)} "
          f"{_f(sv['frac_equilibrium_sites'])} {_f(sv['mobile_water_content_fraction'])}")
    for si, s in enumerate(cfg.solutes, start=1):
        a(f"   Dif.w.      Dif.g.   {'-' * 40} ({si:2d}.solute)")
        a(f"{_f(cfg.diffusion_free_water_m2_per_d)} 0.0")
        a(" Mat     ks         nu         beta      kg    mu_lw   mu_ls   mu_lg   mu_sw"
          "   mu_ss   mu_sg   gamma_w   gamma_s   gamma_g   omega")
        beta = sv["linear_isotherm"]["beta"]
        nu = sv["linear_isotherm"]["nu"]
        for m in cfg.materials:
            # NOTE: no leading material-index column here -- ChemIn reads
            # exactly `(ChPar(jjj+j,M), j=7,20)` (14 values: ks, nu, beta,
            # kg, mu_lw, mu_ls, mu_lg, mu_sw, mu_ss, mu_sg, gamma_w,
            # gamma_s, gamma_g, omega) per material row, with the material
            # index used only as the *loop variable* for the M=1,NMat
            # do-loop, never itself read from the file (confirmed against
            # INPUT.FOR::ChemIn and the ws_r1 reference row, which is bare
            # "ks nu beta kg ... omega" with no leading integer). An
            # erroneous leading index here shifts every column left by one
            # and silently activates spurious Langmuir sorption (nu != 0),
            # which is exactly what happened on the first attempt.
            #
            # Slot map, from INPUT.FOR FORMAT 180 (lines 1428-1430, the engine's
            # own I_CHECK header for this row) and the sink assembly at
            # SOLUTE.FOR:690
            #     g1(i) = -(GamL+GamL1)*ThW
            #             -(GamS+GamS1)*ro*Frac*f_em*xKs*SConc
            #             -(GamG+GamG1)*ThG*Henry
            # Token 5 (ChPar(jjj+11), engine `SinkL1` = GamL) is the coefficient
            # of ThW, i.e. first-order decay of the DISSOLVED phase. Until
            # 2026-08-12 the configured decay was written into token 14
            # (ChPar(jjj+20), engine `Alfa` = Omega), which is not decay at all
            # but the mobile/immobile mass-transfer rate (SOLUTE.FOR:370) and is
            # assembled only inside `if(.not.lEquil)` branches (SOLUTE.FOR:648,
            # 706) -- so it was doubly inert (ledger D2).
            #
            # Token 6 (GamS, the SORBED phase) stays 0.0 deliberately. With only
            # token 5 set the total mass decays at an apparent lambda/R, NOT at
            # lambda; see the load-time message in config.load_config. Turning on
            # bulk decay means setting tokens 5 and 6 together and is a separate,
            # separately-reviewed change.
            ks = m.kd_L_per_kg[s]
            chpar_row = [
                _f(ks),                                   # 1  jjj+7   KS
                _f(nu),                                   # 2  jjj+8   Nu
                _f(beta),                                 # 3  jjj+9   Beta
                "0.0",                                    # 4  jjj+10  Henry
                _f(cfg.decay_lambda_dissolved_per_d),     # 5  jjj+11  SinkL1 GamL
                "0.0",                                    # 6  jjj+12  SinkS1 GamS
                "0.0",                                    # 7  jjj+13  SinkG1 GamG
                "0.0",                                    # 8  jjj+14  SinkL1'
                "0.0",                                    # 9  jjj+15  SinkS1'
                "0.0",                                    # 10 jjj+16  SinkG1'
                "0.0",                                    # 11 jjj+17  SinkL0
                "0.0",                                    # 12 jjj+18  SinkS0
                "0.0",                                    # 13 jjj+19  SinkG0
                "0.0",                                    # 14 jjj+20  Alfa Omega
            ]
            # Count the tokens of the RENDERED STRING, not of the list above.
            # The list is a literal, so len(chpar_row) is fixed at authoring
            # time and a test on it can never fail at runtime; worse, it would
            # not catch the documented hazard, a material index prepended at
            # this join site, which leaves the list at 14 and the row at 15.
            # Splitting the emitted text is what the engine effectively does
            # (list-directed read), so this is the same count INPUT.FOR:1337
            # sees. Re-checked against the file on disk by
            # e1.checks.check_selector_chpar_shape.
            chpar_text = " ".join(chpar_row)
            n_emitted = len(chpar_text.split())
            if n_emitted != N_CHPAR_TOKENS:
                raise AssertionError(
                    f"ChPar row for solute {s!r}, material {m.name!r} renders to "
                    f"{n_emitted} tokens; INPUT.FOR:1337 reads exactly "
                    f"{N_CHPAR_TOKENS}. A miscount shifts every field and "
                    "silently activates Langmuir sorption (nu != 0, "
                    f"INPUT.FOR:1339). Row: {chpar_text!r}"
                )
            a(chpar_text)
    a("kTopSolute  (cTop(i),i=1,NS)  kBotSolute  (cBot(i),i=1,NS)")
    ctop = bc["top_solute"]["cTop_mg_per_L"]
    ctop_vals = " ".join(_f(ctop[s]) for s in cfg.solutes)
    # cBot is still hardcoded. It is unread by the only admitted bottom type
    # (kBotCh=0 sets D(1)=-1, E(1)=1, F(1)=0 without touching cBot,
    # SOLUTE.FOR:823-827), and config.load_config rejects the two types that
    # would read it, naming the key that must be added first. See
    # IMPLEMENTED_BOTTOM_SOLUTE_TYPES in config.py.
    cbot_vals = " ".join(_f(0.0) for _ in cfg.solutes)
    # kTopCh / kBotCh come from boundary_conditions.{top,bottom}_solute.type
    # (ledger D9: both keys were read by nobody and these two integers were
    # string literals here). The values admitted by config.load_config are
    # "cauchy" -> -1 and "zero_gradient" -> 0, and str(-1)/str(0) are the same
    # bytes as the literals they replace, so the archive regenerates unchanged.
    ktopch = K_TOP_CH_CODES[str(bc["top_solute"]["type"])]
    kbotch = K_BOT_CH_CODES[str(bc["bottom_solute"]["type"])]
    a(f"{ktopch} {ctop_vals} {kbotch} {cbot_vals}")
    a("tPulse")
    a(_f(bc["tPulse_d"]))
    a("*** BLOCK END OF INPUT FILE SELECTOR.IN ******************************************")

    out_path = Path(workspace_dir) / "SELECTOR.IN"
    out_path.write_text("\n".join(lines) + "\n", encoding="ascii")
    return out_path


def write_profile_dat(cfg: E1Config, grid: Grid, workspace_dir: Path) -> Path:
    """Write PROFILE.DAT (Block H, nodal information) for one E1 scenario.

    HYDRUS x-coordinate convention: x=0 at the soil surface, x=-domain
    at the bottom (x increases upward), i.e. ``x = -z``. Row 1 = surface
    (top), last row = bottom / water table. Both ``Conc(1..NS)`` and
    ``Sorb(1..NS)`` trailing columns are written unconditionally (matching
    the verified ws_r1 reference exactly): the engine reads only as many
    trailing values as its internal ``lEquil`` state requires and silently
    ignores any extra tokens on the same list-directed record, so writing
    both is the documented, defensive, proven-safe choice regardless of
    which branch (`lEquil` true/false) is active at read time.

    Parameters
    ----------
    cfg : E1Config
        Loaded scenario configuration.
    grid : Grid
        Node column from :func:`e1.grid.build_grid`.
    workspace_dir : Path
        Destination directory (must already exist).

    Returns
    -------
    Path
        Path to the written PROFILE.DAT.
    """
    ns = cfg.n_solutes
    n = grid.n_nodes

    lines: list[str] = []
    a = lines.append
    a("Pcp_File_Version=4")
    a("0")  # number of leading comment lines to skip (none)

    header_cols = "         x         h  Mat  Lay  Beta  Axz  Bxz  Dxz  Temp  " + \
        "  ".join(f"Conc{i}" for i in range(1, ns + 1)) + "  " + \
        "  ".join(f"SConc{i}" for i in range(1, ns + 1))
    a(f"{n} 1 {ns} 1 {header_cols}")

    for i in range(n):
        x = -grid.z_m[i]
        h = grid.h_m[i]
        mat = int(grid.mat[i])
        lay = int(grid.lay[i])
        conc_vals = " ".join(_f(grid.conc_aq_mg_per_L[si, i]) for si in range(ns))
        sorb_vals = " ".join(_f(grid.sorb_mg_per_kg[si, i]) for si in range(ns))
        a(f"{i + 1} {_f(x)} {_f(h)} {mat} {lay} 0 1.0 1.0 1.0 20.0 {conc_vals} {sorb_vals}")

    n_obs = len(grid.obs_row_indices)
    a(str(n_obs))
    if n_obs > 0:
        a(" ".join(str(r) for r in grid.obs_row_indices))

    out_path = Path(workspace_dir) / "PROFILE.DAT"
    out_path.write_text("\n".join(lines) + "\n", encoding="ascii")
    return out_path


def write_atmosph_in(cfg: E1Config, workspace_dir: Path) -> Path:
    """Write ATMOSPH.IN (Block I, atmospheric information) for one E1 scenario.

    One record per day from ``t=atmosph_record_interval_d`` to
    ``t=tMax_d`` (inclusive), Prec switching from ``prec_ponded_m_per_d``
    to ``prec_postpond_m_per_d`` exactly at ``T_pond_d`` (the row at
    ``t=T_pond_d`` itself uses the ponded rate, matching "ponded while
    ``0<=t<=T_pond``"; the very next record, one day later, uses the
    post-pond rate). Terminated by the literal ``end`` marker the engine's
    ``SetBC`` looks for (INPUT.FOR is silent on this; confirmed from
    ``TIME.FOR::SetBC`` and the verified ws_r1 reference file).

    Parameters
    ----------
    cfg : E1Config
        Loaded scenario configuration.
    workspace_dir : Path
        Destination directory (must already exist).

    Returns
    -------
    Path
        Path to the written ATMOSPH.IN.
    """
    bc = cfg.bc["top_flow"]
    tm = cfg.time
    ns = cfg.n_solutes

    dt_rec = float(tm["atmosph_record_interval_d"])
    t_max = float(tm["tMax_d"])
    t_pond = float(bc["T_pond_d"])
    n_rec = int(round(t_max / dt_rec))
    times = [round((k + 1) * dt_rec, 10) for k in range(n_rec)]
    if times[-1] < t_max:
        times[-1] = t_max  # guard against float round-off; must reach tMax exactly

    lines: list[str] = []
    a = lines.append
    a("Pcp_File_Version=4")
    a("*** BLOCK I: ATMOSPHERIC INFORMATION  **********************************")
    a("MaxAL (MaxAL = number of atmospheric data-records)")
    a(str(n_rec))
    a("lDailyVar lSinusVar lLai lBCCycles lInterc")
    a(" ".join([_bool(False)] * 5))
    a("hCritS (max. allowed pressure head at the soil surface)")
    a(_f(bc["h_pond_m"]))
    cols = "    tAtm  Prec  rSoil  rRoot   hCritA  rB  hB  ht  tTop  tBot  Ampl  " + \
        "  ".join(f"cTop{i} cBot{i}" for i in range(1, ns + 1))
    a(cols)

    prec_pond = float(bc["prec_ponded_m_per_d"])
    prec_post = float(bc["prec_postpond_m_per_d"])
    rsoil = float(bc["rSoil_m_per_d"])
    hcrita = float(bc["hCritA_m"])
    # Concentration of the water ENTERING at the surface, per record (Fortran
    # `cT`, TIME.FOR:86-87). This is NOT the SELECTOR.IN cTop, and the two are
    # not the same physical quantity (ledger D10): while the pond exists,
    # SELECTOR's cTop is the pond's OWN mixed concentration, a state variable
    # integrated at HYDRUS.FOR:630-636, and `cT` is what rains into it; once the
    # pond is gone SetChemBC copies cT over cTop at every record
    # (TIME.FOR:196). Two quantities, two keys. Before 2026-08-12 this column
    # was hardcoded and had no configuration surface at all.
    #
    # The cBot column beside it is still hardcoded 0.0 and is still a hidden
    # source: TIME.FOR:168 does cBot(jj)=cB(jj), so it overwrites the SELECTOR
    # cBot at every record exactly as cTop is overwritten. Harmless while
    # everything is zero; recorded here and in config.py's rejection message for
    # the bottom solute types that would read it.
    atm_ctop = cfg.atmosph_cTop_mg_per_L
    zeros_c = " ".join(f"{_f_atm(atm_ctop[s])} 0.0" for s in cfg.solutes)

    for tval in times:
        prec = prec_pond if tval <= t_pond + 1.0e-9 else prec_post
        a(f"{_f(tval)} {_f(prec)} {_f(rsoil)} 0.0 {_f(hcrita)} 0 0 0 0 0 0 {zeros_c}")

    a("end*** END OF INPUT FILE ATMOSPH.IN **********************************")

    out_path = Path(workspace_dir) / "ATMOSPH.IN"
    out_path.write_text("\n".join(lines) + "\n", encoding="ascii")
    return out_path


def write_all_inputs(cfg: E1Config, grid: Grid, workspace_dir: Path) -> dict:
    """Write SELECTOR.IN, PROFILE.DAT and ATMOSPH.IN into ``workspace_dir``.

    Parameters
    ----------
    cfg : E1Config
    grid : Grid
    workspace_dir : Path
        Created if it does not already exist.

    Returns
    -------
    dict
        Mapping of file name -> written Path.
    """
    workspace_dir = Path(workspace_dir)
    workspace_dir.mkdir(parents=True, exist_ok=True)
    return {
        "SELECTOR.IN": write_selector_in(cfg, grid, workspace_dir),
        "PROFILE.DAT": write_profile_dat(cfg, grid, workspace_dir),
        "ATMOSPH.IN": write_atmosph_in(cfg, workspace_dir),
    }
