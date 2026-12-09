!MNH_LIC Copyright 2026-2026 CNRS, Meteo-France and Universite Paul Sabatier
!MNH_LIC This is part of the Meso-NH software governed by the CeCILL-C licence
!MNH_LIC version 1. See LICENSE, CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt
!MNH_LIC for details. version 1.
MODULE MODE_MF_FCT
IMPLICIT NONE
CONTAINS
SUBROUTINE MF_FCT(D, PTSTEP, PRHODJ, PVARM, PVARL, PG, PVARP)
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
!!    does not create new extrema: it stays within the local extrema of PVARM
!!    and PVARL over the layer and its two neighbours (monotonicity).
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
!!    layer. When a correction uses exactly the room left, rounding errors can
!!    make the result cross the bounds (e.g. 0 - epsilon), the corrected solution
!!    is therefore finally bounded (this only changes the values by rounding errors).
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
REAL,                          INTENT(IN)    :: PTSTEP ! time step
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN)    :: PRHODJ ! (dry rho)*J, mass point
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN)    :: PVARM  ! variable at the beginning of the time step
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN)    :: PVARL  ! low-order (upwind) solution
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) :: PG     ! in: antidiffusive flux, out: limited flux
                                                       ! (flux point, zero at the ground, only
                                                       ! the levels IKB:IKE are used)
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT)   :: PVARP  ! corrected solution
!
REAL, DIMENSION(D%NIJT,D%NKT) :: ZRP, ZRM ! R+ and R- coefficients
REAL, DIMENSION(D%NIJT,D%NKT) :: ZBMIN, ZBMAX ! bounds of the corrected solution
REAL :: ZPP, ZPM, ZQP, ZQM
REAL :: ZGTOP ! antidiffusive flux at the top of the layer
INTEGER :: JIJ, JK, JKM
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
ZRP(:,:)=1.
ZRM(:,:)=1.
DO JK=IKB, IKE, IKL
  ! The neighbours are only taken inside the physical domain (the level
  ! IKE+IKL does not exist when there is no halo level, e.g. in AROME)
  IKBOT=JK-IKL
  IKTOP=JK+IKL
  IF (JK==IKB) IKBOT=JK
  IF (JK==IKE) IKTOP=JK
  DO JIJ=IIJB, IIJE
    ! Antidiffusive inflows and outflows (in unit of PRHODJ*VAR/time)
    ! through the bottom (PG(JK)) and the top (zero at the model top) of the layer
    IF (JK==IKE) THEN
      ZGTOP=0.
    ELSE
      ZGTOP=PG(JIJ,IKTOP)
    ENDIF
    ZPP=MAX(0., PG(JIJ,JK)) - MIN(0., ZGTOP)
    ZPM=MAX(0., ZGTOP) - MIN(0., PG(JIJ,JK))
    ZBMAX(JIJ,JK)=MAX(PVARM(JIJ,IKBOT), PVARM(JIJ,JK), PVARM(JIJ,IKTOP), &
                    & PVARL(JIJ,IKBOT), PVARL(JIJ,JK), PVARL(JIJ,IKTOP))
    ZBMIN(JIJ,JK)=MIN(PVARM(JIJ,IKBOT), PVARM(JIJ,JK), PVARM(JIJ,IKTOP), &
                    & PVARL(JIJ,IKBOT), PVARL(JIJ,JK), PVARL(JIJ,IKTOP))
    ZQP=(ZBMAX(JIJ,JK)-PVARL(JIJ,JK)) * PRHODJ(JIJ,JK) / PTSTEP
    ZQM=(PVARL(JIJ,JK)-ZBMIN(JIJ,JK)) * PRHODJ(JIJ,JK) / PTSTEP
    IF (ZPP>0.) ZRP(JIJ,JK)=MIN(1., ZQP/ZPP)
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
!
! Corrected solution
DO JK=IKB, IKE-IKL, IKL
  DO JIJ=IIJB, IIJE
    PVARP(JIJ,JK)=PVARL(JIJ,JK) + PTSTEP*(PG(JIJ,JK)-PG(JIJ,JK+IKL))/PRHODJ(JIJ,JK)
  ENDDO
ENDDO
DO JIJ=IIJB, IIJE
  ! No flux at the model top
  PVARP(JIJ,IKE)=PVARL(JIJ,IKE) + PTSTEP*PG(JIJ,IKE)/PRHODJ(JIJ,IKE)
ENDDO
! Rounding errors of the correction
DO JK=IKB, IKE, IKL
  DO JIJ=IIJB, IIJE
    PVARP(JIJ,JK)=MIN(MAX(PVARP(JIJ,JK), ZBMIN(JIJ,JK)), ZBMAX(JIJ,JK))
  ENDDO
ENDDO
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
!!    zero at the ground flux level (KB). The flux levels outside KB:KE are not set
!!    (the top flux level, KE+KL, does not exist without halo level and is not used).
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
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT) :: PG    ! antidiffusive flux, flux point (KB:KE)
!
INTEGER :: JIJ, JK
!
DO JIJ=D%NIJB, D%NIJE
  PG(JIJ,D%NKB)=0. ! no flux at the ground
ENDDO
DO JK=D%NKB+D%NKL, D%NKE, D%NKL
  DO JIJ=D%NIJB, D%NIJE
    PG(JIJ,JK)=0.5*PCOEF(JIJ,JK)*(PVAR(JIJ,JK)-PVAR(JIJ,JK-D%NKL))
  ENDDO
ENDDO
!
END SUBROUTINE MF_FCT_ANTIDIFF
!
SUBROUTINE MF_FCT_STEP(D, PTSTEP, PIMPL, PEMF, PCONV, PRHODJ, PVARM, PVARS, PFLX)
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
CALL MF_FCT(D, PTSTEP, PRHODJ, PVARM, ZVARL, ZG, PVARS)
DO JK=D%NKB+D%NKL, D%NKE, D%NKL
  DO JIJ=D%NIJB, D%NIJE
    PFLX(JIJ,JK)=PFLX(JIJ,JK)+ZG(JIJ,JK)/PCONV(JIJ,JK)
  ENDDO
ENDDO
!
END SUBROUTINE MF_FCT_STEP
END MODULE MODE_MF_FCT
