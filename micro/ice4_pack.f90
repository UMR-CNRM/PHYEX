MODULE MODI_ICE4_PACK
INTERFACE
SUBROUTINE ICE4_PACK(D, CST, PARAMI, ICEP, ICED, BUCONF, PTSTEP, KRR,&
 OSAVE_MICRO, LDMICRO, OELEC, PEXN, PRHODREF, PPABST, PCIT, PCLDFR, PHLC_HCF,&
 PHLC_HRC, PHLI_HCF, PHLI_HRI, PTHS, PRS, PRREVAV, PRAINFR, PSIGS, PTHT, PRT,&
 PICLDFR, PZZZ, PCONC3D, PSSIO, PSSIU, PIFR, PBUDGETS, PLATHAM_IAGGS, PRCRIAUTI&
, PRCRIAUTC, PICENU)

USE MODD_DIMPHYEX, ONLY: DIMPHYEX_T
USE MODD_BUDGET, ONLY: TBUDGETCONF_T
USE MODD_CST, ONLY: CST_T
USE MODD_PARAM_ICE_N, ONLY: PARAM_ICE_T
USE MODD_RAIN_ICE_DESCR_N, ONLY: RAIN_ICE_DESCR_T
USE MODD_RAIN_ICE_PARAM_N, ONLY: RAIN_ICE_PARAM_T
USE MODD_FIELDS_ADDRESS, ONLY: IBUNUM, IBUNUM_EXTRA
IMPLICIT NONE



TYPE(DIMPHYEX_T), INTENT(IN) :: D
TYPE(CST_T), INTENT(IN) :: CST
TYPE(PARAM_ICE_T), INTENT(IN) :: PARAMI
TYPE(RAIN_ICE_PARAM_T), INTENT(IN) :: ICEP
TYPE(RAIN_ICE_DESCR_T), INTENT(IN) :: ICED
TYPE(TBUDGETCONF_T), INTENT(IN) :: BUCONF
REAL, INTENT(IN) :: PTSTEP
INTEGER, INTENT(IN) :: KRR
LOGICAL, INTENT(IN) :: OSAVE_MICRO
LOGICAL, INTENT(IN) :: OELEC
LOGICAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: LDMICRO
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PEXN
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PRHODREF
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PPABST
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) :: PCIT
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PCLDFR
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) :: PHLC_HCF
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) :: PHLC_HRC
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) :: PHLI_HCF
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) :: PHLI_HRI
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) :: PTHS
REAL, DIMENSION(D%NIJT,D%NKT,KRR), INTENT(INOUT) :: PRS
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) :: PRREVAV
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) :: PRAINFR
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PSIGS
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PICLDFR
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PZZZ
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PCONC3D
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PSSIO
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PSSIU
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PIFR
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) :: PTHT
REAL, DIMENSION(D%NIJT,D%NKT,7), INTENT(INOUT) :: PRT
REAL, DIMENSION(MERGE(D%NIJT,0,OSAVE_MICRO .OR. BUCONF%LBU_ENABLE), MERGE(D%NKT&
,0,OSAVE_MICRO .OR. BUCONF%LBU_ENABLE), MERGE(IBUNUM-IBUNUM_EXTRA,0,OSAVE_MICRO&
 .OR. BUCONF%LBU_ENABLE)), INTENT(OUT) :: PBUDGETS
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL,&
 INTENT(IN) :: PLATHAM_IAGGS
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PRCRIAUTI
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PRCRIAUTC
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PICENU
END SUBROUTINE ICE4_PACK
END INTERFACE
END MODULE MODI_ICE4_PACK
!MNH_LIC Copyright 1995-2025 CNRS, Meteo-France and Universite Paul Sabatier
!MNH_LIC This is part of the Meso-NH software governed by the CeCILL-C licence
!MNH_LIC version 1. See LICENSE, CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt
!MNH_LIC for details. version 1.
!-----------------------------------------------------------------
SUBROUTINE ICE4_PACK(D, CST, PARAMI, ICEP, ICED, BUCONF, PTSTEP, &
                    &KRR, OSAVE_MICRO, LDMICRO, OELEC, &
                    &PEXN, PRHODREF, PPABST, PCIT, PCLDFR, &
                    &PHLC_HCF, PHLC_HRC, PHLI_HCF, PHLI_HRI, &
                    &PTHS, PRS, PRREVAV, PRAINFR, PSIGS, PTHT, PRT, &
                    &PICLDFR, PZZZ, PCONC3D, PSSIO, PSSIU, PIFR, &
                    &PBUDGETS, PLATHAM_IAGGS, PRCRIAUTI, PRCRIAUTC, PICENU)
!     ######################################################################
!
!!****  * -  compute the explicit microphysical sources
!!
!!    PURPOSE
!!    -------
!!      The purpose of this routine is to pack arrays to compute
!!      the microphysics tendencies
!!
!!
!!    METHOD
!!    ------
!!      Pack arrays by chuncks
!!
!!
!!    MODIFICATIONS
!!    -------------
!!     R. El Khatib 28-Apr-2023 Fix (and re-enable) the cache-blocking mechanism on top of phyex
!!     S. Riette Sept 23: all 3D arrays are suppressed from ice4_stepping
!  -----------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE YOMHOOK , ONLY : LHOOK, DR_HOOK, JPHOOK

USE MODD_DIMPHYEX,       ONLY: DIMPHYEX_t
USE MODD_BUDGET,         ONLY: TBUDGETCONF_t
USE MODD_CST,            ONLY: CST_t
USE MODD_PARAM_ICE_n,      ONLY: PARAM_ICE_t
USE MODD_RAIN_ICE_DESCR_n, ONLY: RAIN_ICE_DESCR_t
USE MODD_RAIN_ICE_PARAM_n, ONLY: RAIN_ICE_PARAM_t
USE MODD_FIELDS_ADDRESS, ONLY : & ! common fields adress
      & IRV,     & ! Water vapor
      & IRC,     & ! Cloud water
      & IRR,     & ! Rain water
      & IRI,     & ! Pristine ice
      & IRS,     & ! Snow/aggregate
      & IRG,     & ! Graupel
      & IRH,     & ! Hail
      & IBUNUM,       & ! Number of tendency terms
      & IBUNUM_EXTRA
! Number of extra tendency terms
!
USE MODI_ICE4_STEPPING, ONLY: ICE4_STEPPING
!
IMPLICIT NONE

!NOTES ON SIZES
!If we pack:
! - ISIZE is the number of relevant point (with mixing ratio different from 0)
! - IPROMA is the size of bloc of points
!If we do not pack:
! - ISIZE is the total number of points
! - IPROMA is null for memory saving
!
!When we do not pack, we can transmit directly the 3D arrays to the ice4_stepping subroutine, we do not need
!to copy the values. It is why IPROMA is null because we do not need these arrays.


!
!*       0.1   Declarations of dummy arguments :
!
!
!
TYPE(DIMPHYEX_t),         INTENT(IN)    :: D
TYPE(CST_t),              INTENT(IN)    :: CST
TYPE(PARAM_ICE_t),        INTENT(IN)    :: PARAMI
TYPE(RAIN_ICE_PARAM_t),   INTENT(IN)    :: ICEP
TYPE(RAIN_ICE_DESCR_t),   INTENT(IN)    :: ICED
TYPE(TBUDGETCONF_t),      INTENT(IN)    :: BUCONF
REAL,                     INTENT(IN)    :: PTSTEP  ! Double Time step (single if cold start)
INTEGER,                  INTENT(IN)    :: KRR     ! Number of moist variable
LOGICAL,                  INTENT(IN)    :: OSAVE_MICRO  ! If true, microphysical tendencies are saved
LOGICAL,                  INTENT(IN)    :: OELEC        ! if true, cloud electricity is activated
LOGICAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN)   :: LDMICRO ! mask to limit computation
!
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    :: PEXN    ! Exner function
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    :: PRHODREF! Reference density
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    :: PPABST  ! absolute pressure at t
!
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(INOUT) :: PCIT    ! Pristine ice n.c. at t
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    :: PCLDFR  ! Cloud fraction
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(INOUT) :: PHLC_HCF
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(INOUT) :: PHLC_HRC
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(INOUT) :: PHLI_HCF
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(INOUT) :: PHLI_HRI
!
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(INOUT) :: PTHS    ! Theta source
REAL, DIMENSION(D%NIJT,D%NKT,KRR),   INTENT(INOUT) :: PRS    ! m.r. source
!
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(INOUT) :: PRREVAV! Rain evap profile
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(INOUT) :: PRAINFR !Precipitation fraction
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    :: PSIGS   ! Sigma_s at t
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    :: PICLDFR
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    :: PZZZ
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    :: PCONC3D
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    :: PSSIO   ! Super-saturation with respect to ice in the supersaturated fraction
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    :: PSSIU   ! Sub-saturation with respect to ice in the  subsaturated fraction 
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    :: PIFR    ! Ratio cloud ice moist part to dry part 
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(INOUT) :: PTHT
REAL, DIMENSION(D%NIJT,D%NKT,7), INTENT(INOUT) :: PRT
REAL, DIMENSION(MERGE(D%NIJT,0,OSAVE_MICRO .OR. BUCONF%LBU_ENABLE), &
                MERGE(D%NKT,0,OSAVE_MICRO .OR. BUCONF%LBU_ENABLE), &
                MERGE(IBUNUM-IBUNUM_EXTRA,0,OSAVE_MICRO .OR. BUCONF%LBU_ENABLE)), &
                                          INTENT(OUT) :: PBUDGETS  ! Microphysical tendencies
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), &
                                          OPTIONAL, INTENT(IN)    :: PLATHAM_IAGGS  ! E Function to simulate
                                                                          ! enhancement of IAGGS
! SPP perturbation arrays
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    :: PRCRIAUTI ! ri->rs threshold
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    :: PRCRIAUTC ! rc->rr threshold
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    :: PICENU    ! nucleation factor
!
!
!*       0.2   Declarations of local variables :
!
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE
!
INTEGER :: IPROMA ! cache-blocking factor for microphysic loop
INTEGER :: ISIZE
INTEGER :: IGPBLKS
INTEGER :: JIJ, JK
INTEGER :: IKT, IKTB, IKTE, IIJT, IIJB, IIJE
INTEGER :: ISTIJ, ISTK
!
!For packing
INTEGER :: IMICRO ! Case r_x>0 locations
INTEGER :: JL, JV
!
INTEGER :: IC, JMICRO, IDX
LOGICAL :: LLSIGMA_RC, LL_AUCV_ADJU
TYPE(DIMPHYEX_t) :: DD
!
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ICE4_PACK', 0, ZHOOK_HANDLE)
!
!*       1.     GENERALITIES
!               ------------
!
IKT=D%NKT
IKTB=D%NKTB
IKTE=D%NKTE
IIJT=D%NIJT
IIJB=D%NIJB
IIJE=D%NIJE
!
LLSIGMA_RC=(PARAMI%CSUBG_AUCV_RC=='PDF ' .AND. PARAMI%CSUBG_PR_PDF=='SIGM')
LL_AUCV_ADJU=(PARAMI%CSUBG_AUCV_RC=='ADJU' .OR. PARAMI%CSUBG_AUCV_RI=='ADJU')
!
ISIZE=0

DO JK=1,D%NKT
  DO JIJ=1,D%NIJT
    IF(LDMICRO(JIJ,JK)) ISIZE=ISIZE+1 ! Number of points with active microphysics
  END DO
END DO
!PARAMI%NPROMICRO is the requested size for cache_blocking loop
!IPROMA is the effective size
!This parameter must be computed here because it is used for array dimensioning in ice4_pack
IF (PARAMI%NPROMICRO > 0 .AND. ISIZE > 0) THEN
  ! Cache-blocking is active
  ! number of chunks :
  IGPBLKS = (ISIZE-1)/MIN(PARAMI%NPROMICRO,ISIZE)+1
  ! Adjust IPROMA to limit the number of small chunks
  IPROMA=(ISIZE-1)/IGPBLKS+1
ELSE
  IPROMA=ISIZE ! no cache-blocking
ENDIF

CALL ICE4_PACK_LOOP
!
IF (LHOOK) CALL DR_HOOK('ICE4_PACK', 1, ZHOOK_HANDLE)

CONTAINS

SUBROUTINE ICE4_PACK_LOOP 

REAL, DIMENSION(IPROMA) :: &
                        & ZCIT,     & ! Pristine ice conc. at t
                        & ZICLDFR,  & ! Ice cloud fraction
                        & ZZZZ,     & ! model level height
                        & ZCONC3D,  & ! Cloud droplet number concentration at t
                        & ZSSIO,    & ! Super-saturation with respect to ice in the supersaturated fraction
                        & ZSSIU,    & ! Sub-saturation with respect to ice in the  subsaturated fraction
                        & ZIFR,     & ! Ratio cloud ice moist part to dry part
                        & ZRHODREF, & ! RHO Dry REFerence
                        & ZPABST,   & ! Pressure
                        & ZEXN,     & ! EXNer Pressure
                        & ZCLDFR,   & ! Cloud fraction
                        & ZHLC_HCF, & ! HLCLOUDS : fraction of High Cloud Fraction in grid
                        & ZHLC_HRC, & ! HLCLOUDS : LWC that is High LWC in grid
                        & ZHLI_HCF, &
                        & ZHLI_HRI, &
                        & ZRAINFR,  &
                        & ZRREVAV,  &
                        & ZSIGS,    & ! Standard deviation of rc at time t
                        & ZTHT,     &
                        & ZTHS,   &
                        & ZCRIT,   & ! SPP ri->rs threshold (packed)
                        & ZCRTC,   & ! SPP rc->rr threshold (packed)
                        & ZICENU     ! SPP nucleation factor (packed)
LOGICAL, DIMENSION(IPROMA) :: LLMICRO
!
!Output packed tendencies (for budgets only)
REAL, DIMENSION(IPROMA, IBUNUM-IBUNUM_EXTRA) :: ZBUDGETS
!
REAL, DIMENSION(IPROMA,7) :: ZRT !Packed variables
REAL, DIMENSION(IPROMA,7) :: ZRS !To take into acount external tendencies inside the splitting
!
!For retroaction of E on IAGGS
REAL, DIMENSION(MERGE(IPROMA,0,OELEC)) :: ZLATHAM_IAGGS
!
INTEGER, DIMENSION(IPROMA) :: I1,I2 ! Used to replace the COUNT and PACK intrinsics on variables

!
!*       2.     POINT SELECTION
!               ---------------
!
!  optimization by looking for locations where
!  the microphysical fields are larger than a minimal value only !!!
!
PBUDGETS(:,:,:)=0.

IF (ISIZE == 0) RETURN

!
!*       3.     CACHE-BLOCKING LOOP
!               -------------------
!

! starting indexes :
IC=0
ISTK=IKTB
ISTIJ=IIJB
DO JMICRO=1,ISIZE,IPROMA

  IMICRO=MIN(IPROMA,ISIZE-JMICRO+1)
  !
  !*       4.     PACKING
  !               -------
  !

  ! Setup packing parameters
!$acc kernels
!$acc loop seq
  OUTER_LOOP: DO JK = ISTK, IKTE
    IF (ANY(LDMICRO(:,JK))) THEN
      !$acc loop gang vector independent
      DO JIJ = ISTIJ, IIJE
        IF (LDMICRO(JIJ,JK)) THEN
          !$acc atomic capture
          IC=IC+1
          IDX=IC !change of variable to use acc atomic capture (IC is shared)
          !$acc end atomic
          LLMICRO(IDX)=.TRUE.
          ! Initialization of variables in packed format :
          ZTHT(IDX)=PTHT(JIJ, JK)
          ZRT(IDX, IRV)=PRT(JIJ, JK, IRV)
          ZRT(IDX, IRC)=PRT(JIJ, JK, IRC)
          ZRT(IDX, IRR)=PRT(JIJ, JK, IRR)
          ZRT(IDX, IRI)=PRT(JIJ, JK, IRI)
          ZRT(IDX, IRS)=PRT(JIJ, JK, IRS)
          ZRT(IDX, IRG)=PRT(JIJ, JK, IRG)
          IF (KRR==7) THEN
            ZRT(IDX, IRH)=PRT(JIJ, JK, IRH)
          ENDIF
          IF (PARAMI%LEXT_TEND) THEN
            !The th tendency is not related to a mixing ratio change, there is no exn/exnref issue here
            ZTHS(IDX)=PTHS(JIJ, JK)
            ZRS(IDX, IRV)=PRS(JIJ, JK, IRV)
            ZRS(IDX, IRC)=PRS(JIJ, JK, IRC)
            ZRS(IDX, IRR)=PRS(JIJ, JK, IRR)
            ZRS(IDX, IRI)=PRS(JIJ, JK, IRI)
            ZRS(IDX, IRS)=PRS(JIJ, JK, IRS)
            ZRS(IDX, IRG)=PRS(JIJ, JK, IRG)
            IF (KRR==7) THEN
              ZRS(IDX, IRH)=PRS(JIJ, JK, IRH)
            ENDIF
          ENDIF
          ZCIT       (IDX)=PCIT    (JIJ, JK)
          ZCLDFR     (IDX)=PCLDFR  (JIJ, JK)
          ZRHODREF   (IDX)=PRHODREF(JIJ, JK)
          ZPABST     (IDX)=PPABST  (JIJ, JK)
          ZEXN       (IDX)=PEXN    (JIJ, JK)
          ZCRIT      (IDX)=PRCRIAUTI(JIJ, JK)
          ZCRTC      (IDX)=PRCRIAUTC(JIJ, JK)
          ZICENU     (IDX)=PICENU   (JIJ, JK)
          ZICLDFR    (IDX)=PICLDFR (JIJ, JK)
          ZZZZ       (IDX)=PZZZ    (JIJ, JK)
          ZCONC3D    (IDX)=PCONC3D (JIJ, JK)
          ZSSIO      (IDX)=PSSIO   (JIJ, JK)
          ZSSIU      (IDX)=PSSIU   (JIJ, JK)
          ZIFR       (IDX)=PIFR    (JIJ, JK)
          IF(LLSIGMA_RC) THEN
            ZSIGS(IDX)    =PSIGS   (JIJ, JK)
          ENDIF
          IF (LL_AUCV_ADJU) THEN
            ZHLC_HCF(IDX) = PHLC_HCF(JIJ, JK)
            ZHLC_HRC(IDX) = PHLC_HRC(JIJ, JK)
            ZHLI_HCF(IDX) = PHLI_HCF(JIJ, JK)
            ZHLI_HRI(IDX) = PHLI_HRI(JIJ, JK)
          ENDIF
          ZRAINFR(IC)=PRAINFR(JIJ, JK)
          IF (OELEC) ZLATHAM_IAGGS(IC) = PLATHAM_IAGGS(JIJ, JK)
          ! Save indices for later usages:
          I1(IDX) = JIJ
          I2(IDX) = JK
          IF (IC==IMICRO) THEN
            ! the end of the chunk has been reached, then reset the starting index :
            ISTIJ=JIJ+1
            IF (ISTIJ <= IIJE) THEN
              !$acc atomic write
              ISTK=JK
              !$acc end atomic
            ELSE
              ! end of line, restart from 1 and increment upper loop
              ISTIJ=D%NIJB
              !$acc atomic write
              ISTK=JK+1
              !$acc end atomic
              IF (ISTK > IKTE) THEN
                ! end of line, restart from 1
                !$acc atomic write
                ISTK=IKTB
                !$acc end atomic
              ENDIF
            ENDIF
#ifndef MNH_OPENACC
            IC=0
            EXIT OUTER_LOOP
#endif
          ENDIF
        ENDIF
      ENDDO
    ENDIF
    ! restart inner loop on JIJ :
    ISTIJ=IIJB
  ENDDO OUTER_LOOP
!$acc end kernels
  !
  !*       5.     TENDENCIES COMPUTATION
  !               ----------------------
  !

  DD = D 
  DD%NIJT = IPROMA
  DD%NIJB = 1 
  DD%NIJE = IMICRO

  CALL ICE4_STEPPING(DD, CST, PARAMI, ICEP, ICED, BUCONF, PTSTEP, &
                    &KRR, OSAVE_MICRO, LLMICRO, OELEC, &
                    &ZEXN, ZRHODREF, &
                    &ZPABST, ZCIT, ZCLDFR, &
                    &ZHLC_HCF, ZHLC_HRC, &
                    &ZHLI_HCF, ZHLI_HRI, &
                    &ZTHS, ZRS, ZRREVAV, &
                    &ZRAINFR, ZSIGS, &
                    &ZTHT, ZRT, &
                    &ZICLDFR, ZZZZ, ZCONC3D, &
                    &ZSSIO, ZSSIU, ZIFR, &
                    &ZBUDGETS, &
                    &ZLATHAM_IAGGS, ZCRIT, ZCRTC, ZICENU)
  !
  !*       6.     UNPACKING
  !               ---------
  !
!$acc kernels
!$acc loop independent
  DO JL=1, IMICRO
    PCIT  (I1(JL),I2(JL))=ZCIT   (JL)
    PRREVAV(I1(JL),I2(JL))=ZRREVAV(JL)
    PRT(I1(JL),I2(JL),IRV)=ZRT(JL, IRV)
    PRT(I1(JL),I2(JL),IRC)=ZRT(JL, IRC)
    PRT(I1(JL),I2(JL),IRR)=ZRT(JL, IRR)
    PRT(I1(JL),I2(JL),IRI)=ZRT(JL, IRI)
    PRT(I1(JL),I2(JL),IRS)=ZRT(JL, IRS)
    PRT(I1(JL),I2(JL),IRG)=ZRT(JL, IRG)
    IF (KRR==7) THEN
      PRT(I1(JL),I2(JL),IRH)=ZRT(JL, IRH)
    ENDIF
    PRAINFR(I1(JL),I2(JL))=ZRAINFR(JL)
  ENDDO
!$acc end kernels
  IF(BUCONF%LBU_ENABLE .OR. OSAVE_MICRO) THEN
!$acc kernels
!$acc loop independent collapse(2)
    DO JV=1, IBUNUM-IBUNUM_EXTRA
      DO JL=1, IMICRO
        PBUDGETS(I1(JL),I2(JL),JV)=ZBUDGETS(JL, JV)
      ENDDO
    ENDDO
!$acc end kernels
  ENDIF


ENDDO ! JMICRO

END SUBROUTINE ICE4_PACK_LOOP

END SUBROUTINE ICE4_PACK
