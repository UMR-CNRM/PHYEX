!MNH_LIC Copyright 2026-2026 CNRS, Meteo-France and Universite Paul Sabatier
!MNH_LIC This is part of the Meso-NH software governed by the CeCILL-C licence
!MNH_LIC version 1. See LICENSE, CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt
!MNH_LIC for details. version 1.
MODULE MODE_MF_FCT
IMPLICIT NONE
CONTAINS
SUBROUTINE MF_FCT(D, KBOUND, PTSTEP, PRHODJ, PVARM, PVARL, PG, PVARP)
!
!$ACDC singlecolumn
!
!!****  *MF_FCT* - Flux-corrected transport (Zalesak, 1979) correction of the
!!                 compensating subsidence of the mass-flux mixing
!!
!!    PURPOSE
!!    -------
!!      The low-order solution PVARL is obtained with the upwind environmental
!!    value at the flux levels (positive definite). The antidiffusive flux PG
!!    (centred minus upwind flux) is limited so that the corrected solution
!!    stays within bounds:
!!      KBOUND=0: no limitation (full correction),
!!      KBOUND=1: positivity (lower bound 0, no upper bound),
!!      KBOUND=2: monotonicity (local extrema of PVARM and PVARL over the
!!                layer and its two neighbours).
!!
!!**  METHOD
!!    ------
!!      The change of the variable due to a flux G at the flux levels is
!!    dVAR(k)/dt = (G(k)-G(k+KL)) / PRHODJ(k), the flux level k being at the
!!    bottom of the mass level k (same convention as MF_TURB and MF_TURB_EXPL).
!!      For each layer, the sum of the antidiffusive inflows (P+) and outflows
!!    (P-) are compared to the room left by the low-order solution (Q+, Q-):
!!    R+=MIN(1, Q+/P+), R-=MIN(1, Q-/P-). The flux at a flux level is
!!    multiplied by the minimum of R- of the donor layer and R+ of the receiving
!!    layer. The room left (Q+, Q-) is reduced by a relative margin XFCT_MARGIN so
!!    that the rounding errors of the correction cannot cross the bounds (with a
!!    correction using exactly the room left, the result would be 0 +/- epsilon).
!!    As this margin is not sufficient for subnormal values, the corrected
!!    solution is finally bounded (this only changes the values by rounding errors).
!!
!!    REFERENCE
!!    ---------
!!      Zalesak, S. T., 1979: Fully multidimensional flux-corrected transport
!!      algorithms for fluids. J. Comput. Phys., 31, 335-362.
!!
!!    AUTHOR
!!    ------
!!      S. Riette       * Meteo France *
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    Dec 2026
!-------------------------------------------------------------------------------
!
USE MODD_DIMPHYEX, ONLY: DIMPHYEX_t
USE YOMHOOK,       ONLY: LHOOK, DR_HOOK, JPHOOK
!
IMPLICIT NONE
!
TYPE(DIMPHYEX_t),              INTENT(IN)    :: D
INTEGER,                       INTENT(IN)    :: KBOUND ! 0: none, 1: positivity, 2: monotonicity
REAL,                          INTENT(IN)    :: PTSTEP ! time step
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN)    :: PRHODJ ! (dry rho)*J, mass point
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN)    :: PVARM  ! variable at the beginning of the time step
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN)    :: PVARL  ! low-order (upwind) solution
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) :: PG     ! in: antidiffusive flux, out: limited flux
                                                       ! (flux point, zero at the boundaries)
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT)   :: PVARP  ! corrected solution
!
REAL, DIMENSION(D%NIJT,D%NKT) :: ZRP, ZRM ! R+ and R- coefficients
REAL, DIMENSION(D%NIJT,D%NKT) :: ZBMIN, ZBMAX ! bounds of the corrected solution
REAL :: ZPP, ZPM, ZQP, ZQM, ZMAX, ZMIN
REAL, PARAMETER :: XFCT_MARGIN=1.E-6 ! relative margin on the room left by the low-order solution
INTEGER :: JIJ, JK, JKM, JKP
INTEGER :: IIJB, IIJE, IKB, IKE, IKL, IKT, IKBOT, IKTOP
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE
!
IF (LHOOK) CALL DR_HOOK('MF_FCT',0,ZHOOK_HANDLE)
!
IIJB=D%NIJB
IIJE=D%NIJE
IKB=D%NKB
IKE=D%NKE
IKL=D%NKL
IKT=D%NKT
!
IF (KBOUND>0) THEN
  ZRP(:,:)=1.
  ZRM(:,:)=1.
  DO JK=IKB, IKE, IKL
    JKM=JK-IKL
    JKP=JK+IKL
    DO JIJ=IIJB, IIJE
      ! Antidiffusive inflows and outflows (in unit of PRHODJ*VAR/time)
      ZPP=MAX(0., PG(JIJ,JK)) - MIN(0., PG(JIJ,JKP))
      ZPM=MAX(0., PG(JIJ,JKP)) - MIN(0., PG(JIJ,JK))
      IF (KBOUND==1) THEN
        ZBMIN(JIJ,JK)=MIN(0., PVARL(JIJ,JK)) ! negative values of the low-order solution are kept
        ZBMAX(JIJ,JK)=HUGE(1.)
        ZQM=MAX(0., PVARL(JIJ,JK)) * (1.-XFCT_MARGIN) * PRHODJ(JIJ,JK) / PTSTEP
        ZRP(JIJ,JK)=1.
      ELSE
        ! The neighbours are only taken inside the physical domain
        IKBOT=JKM
        IKTOP=JKP
        IF (JK==IKB) IKBOT=JK
        IF (JK==IKE) IKTOP=JK
        ZMAX=MAX(PVARM(JIJ,IKBOT), PVARM(JIJ,JK), PVARM(JIJ,IKTOP), &
               & PVARL(JIJ,IKBOT), PVARL(JIJ,JK), PVARL(JIJ,IKTOP))
        ZMIN=MIN(PVARM(JIJ,IKBOT), PVARM(JIJ,JK), PVARM(JIJ,IKTOP), &
               & PVARL(JIJ,IKBOT), PVARL(JIJ,JK), PVARL(JIJ,IKTOP))
        ZBMIN(JIJ,JK)=MIN(ZMIN, PVARL(JIJ,JK))
        ZBMAX(JIJ,JK)=MAX(ZMAX, PVARL(JIJ,JK))
        ZQP=MAX(0., ZMAX-PVARL(JIJ,JK)) * (1.-XFCT_MARGIN) * PRHODJ(JIJ,JK) / PTSTEP
        ZQM=MAX(0., PVARL(JIJ,JK)-ZMIN) * (1.-XFCT_MARGIN) * PRHODJ(JIJ,JK) / PTSTEP
        IF (ZPP>0.) ZRP(JIJ,JK)=MIN(1., ZQP/ZPP)
      ENDIF
      IF (ZPM>0.) ZRM(JIJ,JK)=MIN(1., ZQM/ZPM)
    ENDDO
  ENDDO
  !
  ! Limitation of the fluxes (interior flux levels only, PG being zero elsewhere)
  DO JK=IKB+IKL, IKE, IKL
    JKM=JK-IKL
    DO JIJ=IIJB, IIJE
      IF (PG(JIJ,JK)>=0.) THEN
        ! upward antidiffusive flux, from JKM to JK
        PG(JIJ,JK)=PG(JIJ,JK)*MIN(ZRM(JIJ,JKM), ZRP(JIJ,JK))
      ELSE
        ! downward antidiffusive flux, from JK to JKM
        PG(JIJ,JK)=PG(JIJ,JK)*MIN(ZRP(JIJ,JKM), ZRM(JIJ,JK))
      ENDIF
    ENDDO
  ENDDO
ENDIF
!
! Corrected solution
PVARP(:,:)=PVARL(:,:)
DO JK=IKB, IKE, IKL
  JKP=JK+IKL
  DO JIJ=IIJB, IIJE
    PVARP(JIJ,JK)=PVARL(JIJ,JK) + PTSTEP*(PG(JIJ,JK)-PG(JIJ,JKP))/PRHODJ(JIJ,JK)
  ENDDO
ENDDO
IF (KBOUND>0) THEN
  ! Rounding errors (subnormal values)
  DO JK=IKB, IKE, IKL
    DO JIJ=IIJB, IIJE
      PVARP(JIJ,JK)=MIN(MAX(PVARP(JIJ,JK), ZBMIN(JIJ,JK)), ZBMAX(JIJ,JK))
    ENDDO
  ENDDO
ENDIF
DO JIJ=IIJB, IIJE
  PVARP(JIJ,D%NKA)=PVARP(JIJ,IKB)
  PVARP(JIJ,D%NKU)=PVARP(JIJ,IKE)
ENDDO
!
IF (LHOOK) CALL DR_HOOK('MF_FCT',1,ZHOOK_HANDLE)
END SUBROUTINE MF_FCT
!
SUBROUTINE MF_FCT_ANTIDIFF(D, PCOEF, PVAR, PG)
!
!$ACDC singlecolumn
!
!!****  *MF_FCT_ANTIDIFF* - antidiffusive flux of the compensating subsidence
!!
!!    The flux of the mass-flux mixing is PEMF*(VAR_UP - VAR_F), VAR_F being the
!!    environmental value at the flux level. The difference between the centred
!!    and the upwind fluxes is PEMF*(VAR(k)-VAR(k-KL))/2, VAR(k) being the mass
!!    level above the flux level k. The result is multiplied by PCOEF (the
!!    coefficient converting the flux into PRHODJ*VAR/time units) and is set to
!!    zero at the boundary flux levels (KB and KE+KL) and outside the domain.
!!
!!    AUTHOR
!!    ------
!!      S. Riette       * Meteo France *
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    Dec 2026
!-------------------------------------------------------------------------------
!
USE MODD_DIMPHYEX, ONLY: DIMPHYEX_t
!
IMPLICIT NONE
!
TYPE(DIMPHYEX_t),              INTENT(IN)  :: D
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN)  :: PCOEF ! mass flux * conversion coefficient, flux point
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN)  :: PVAR  ! variable, mass point
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT) :: PG    ! antidiffusive flux, flux point
!
INTEGER :: JIJ, JK
!
PG(:,:)=0.
DO JK=D%NKB+D%NKL, D%NKE, D%NKL
  DO JIJ=D%NIJB, D%NIJE
    PG(JIJ,JK)=0.5*PCOEF(JIJ,JK)*(PVAR(JIJ,JK)-PVAR(JIJ,JK-D%NKL))
  ENDDO
ENDDO
!
END SUBROUTINE MF_FCT_ANTIDIFF
!
SUBROUTINE MF_FCT_STEP(D, KBOUND, PTSTEP, PIMPL, PEMF, PCONV, PRHODJ, PVARM, PVARS, PFLX)
!
!$ACDC singlecolumn
!
!!****  *MF_FCT_STEP* - FCT correction of a low-order (upwind) solution of the
!!                      mass-flux mixing
!!
!!    The antidiffusive flux is computed with the variable at the implicit time
!!    level PIMPL*PVARS+(1-PIMPL)*PVARM, it is limited by MF_FCT, then the
!!    solution PVARS and the flux PFLX are corrected.
!!    PCONV converts a flux (PFLX unit) into PRHODJ*VAR/time unit at the flux
!!    levels (MZM(PRHODJ)/PDZZ for MF_TURB, 1 for MF_TURB_EXPL).
!!
!!    AUTHOR
!!    ------
!!      S. Riette       * Meteo France *
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    Dec 2026
!-------------------------------------------------------------------------------
!
USE MODD_DIMPHYEX, ONLY: DIMPHYEX_t
!
IMPLICIT NONE
!
TYPE(DIMPHYEX_t),              INTENT(IN)    :: D
INTEGER,                       INTENT(IN)    :: KBOUND ! 0: none, 1: positivity, 2: monotonicity
REAL,                          INTENT(IN)    :: PTSTEP ! time step
REAL,                          INTENT(IN)    :: PIMPL  ! implicit weight
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN)    :: PEMF   ! mass flux (PFLX=PEMF*(VAR_UP-VAR_F)), flux point
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN)    :: PCONV  ! conversion coefficient, flux point
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN)    :: PRHODJ ! (dry rho)*J, mass point
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN)    :: PVARM  ! variable at the beginning of the time step
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) :: PVARS  ! in: low-order solution, out: corrected solution
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) :: PFLX   ! in: low-order flux, out: corrected flux
!
REAL, DIMENSION(D%NIJT,D%NKT) :: ZCOEF, ZVAR, ZG, ZVARL
INTEGER :: JIJ, JK
!
DO JK=1, D%NKT
  DO JIJ=D%NIJB, D%NIJE
    ZCOEF(JIJ,JK)=PEMF(JIJ,JK)*PCONV(JIJ,JK)
    ZVAR(JIJ,JK)=PIMPL*PVARS(JIJ,JK)+(1.-PIMPL)*PVARM(JIJ,JK)
    ZVARL(JIJ,JK)=PVARS(JIJ,JK)
  ENDDO
ENDDO
CALL MF_FCT_ANTIDIFF(D, ZCOEF, ZVAR, ZG)
CALL MF_FCT(D, KBOUND, PTSTEP, PRHODJ, PVARM, ZVARL, ZG, PVARS)
DO JK=D%NKB+D%NKL, D%NKE, D%NKL
  DO JIJ=D%NIJB, D%NIJE
    PFLX(JIJ,JK)=PFLX(JIJ,JK)+ZG(JIJ,JK)/PCONV(JIJ,JK)
  ENDDO
ENDDO
!
END SUBROUTINE MF_FCT_STEP
END MODULE MODE_MF_FCT
