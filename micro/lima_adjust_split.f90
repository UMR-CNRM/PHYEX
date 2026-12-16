MODULE MODI_LIMA_ADJUST_SPLIT
INTERFACE
SUBROUTINE LIMA_ADJUST_SPLIT(LIMAP, LIMAW, TNSV, D, CST, ICEP, NEBN, TURBN,&
 PARAMI, BUCONF, TBUDGETS, KBUDGETS, KRR, HCONDENS, HLAMBDA3, KCARB, KSOA, KSP,&
 ODUST, OSALT, OORILAM, OSUBG_COND, OSIGMAS, PTSTEP, PSIGQSAT, PRHODREF, PRHODJ&
, PEXNREF, PSIGS, OMFCONV, PMFCONV,PPABST, PZZ, PDTHRAD, PW_NU, PRT, PRS, PSVT,&
 PSVS, HACTCCN, PAERO,PSOLORG, PMI, PTHS, OCOMPUTE_SRC, PSRCS, PCLDFR, PICEFR,&
 PRC_MF, PRI_MF, PCF_MF, PRCRIAUTI, PRCRIAUTC, PICE_CLD_WGT, PWEIGHT_MF_CLOUD,&
 PHLC_HRC, PHLC_HCF, PHLI_HRI, PHLI_HCF, PHLC_HRC_MF, PHLC_HCF_MF, PHLI_HRI_MF,&
 PHLI_HCF_MF )
USE MODD_BUDGET, ONLY: TBUDGETCONF_T, TBUDGETDATA_PTR
USE MODD_CST, ONLY: CST_T
USE MODD_NSV, ONLY: NSV_T
USE MODD_PARAM_LIMA, ONLY: PARAM_LIMA_T
USE MODD_PARAM_LIMA_WARM, ONLY: PARAM_LIMA_WARM_T
USE MODD_PARAM_ICE_N, ONLY: PARAM_ICE_T
USE MODD_RAIN_ICE_PARAM_N, ONLY: RAIN_ICE_PARAM_T
USE MODD_NEB_N, ONLY: NEB_T
USE MODD_TURB_N, ONLY: TURB_T
USE MODD_DIMPHYEX, ONLY: DIMPHYEX_T
IMPLICIT NONE
TYPE(PARAM_LIMA_T),INTENT(IN)::LIMAP
TYPE(PARAM_LIMA_WARM_T),INTENT(IN)::LIMAW
TYPE(NSV_T), INTENT(IN) :: TNSV
TYPE(DIMPHYEX_T), INTENT(IN) :: D
TYPE(CST_T), INTENT(IN) :: CST
TYPE(RAIN_ICE_PARAM_T), INTENT(IN) :: ICEP
TYPE(NEB_T), INTENT(IN) :: NEBN
TYPE(TURB_T), INTENT(IN) :: TURBN
TYPE(PARAM_ICE_T), INTENT(IN) :: PARAMI
TYPE(TBUDGETCONF_T), INTENT(IN) :: BUCONF
TYPE(TBUDGETDATA_PTR), DIMENSION(KBUDGETS), INTENT(INOUT) :: TBUDGETS
INTEGER, INTENT(IN) :: KBUDGETS
INTEGER, INTENT(IN) :: KRR
CHARACTER(LEN=80), INTENT(IN) :: HCONDENS
CHARACTER(LEN=4), INTENT(IN) :: HLAMBDA3
LOGICAL, INTENT(IN) :: OSUBG_COND
LOGICAL, INTENT(IN) :: OSIGMAS
REAL, INTENT(IN) :: PTSTEP
REAL, DIMENSION(D%NIJT), INTENT(IN) :: PSIGQSAT
REAL, DIMENSION(D%NIJT, D%NKT), INTENT(IN) :: PRHODREF
REAL, DIMENSION(D%NIJT, D%NKT), INTENT(IN) :: PRHODJ
REAL, DIMENSION(D%NIJT, D%NKT), INTENT(IN) :: PEXNREF
REAL, DIMENSION(MERGE(D%NIJT,0,NEBN%LSUBG_COND), MERGE(D%NKT,0&
,NEBN%LSUBG_COND)), INTENT(IN) :: PSIGS
LOGICAL, INTENT(IN) :: OMFCONV
REAL, DIMENSION(MERGE(D%NIJT,0,OMFCONV), MERGE(D%NKT,0,OMFCONV)), INTENT(IN) ::&
 PMFCONV
REAL, DIMENSION(D%NIJT, D%NKT), INTENT(IN) :: PPABST
REAL, DIMENSION(D%NIJT, D%NKT), INTENT(IN) :: PZZ
REAL, DIMENSION(MERGE(D%NIJT,0,LIMAP%LACTIT), MERGE(D%NKT, 0,LIMAP%LACTIT)),&
 INTENT(IN) :: PDTHRAD
REAL, DIMENSION(D%NIJT, D%NKT), INTENT(IN) :: PW_NU
INTEGER, INTENT(IN) :: KCARB, KSOA, KSP
LOGICAL, INTENT(IN) :: ODUST, OSALT, OORILAM
REAL, DIMENSION(D%NIJT, D%NKT ,TNSV%NSV), INTENT(INOUT) :: PAERO
REAL, DIMENSION(MERGE(D%NIJT,0,OORILAM), MERGE(D%NKT,0,OORILAM), MERGE(KSOA,0&
,OORILAM)), INTENT(IN) :: PSOLORG
REAL, DIMENSION(MERGE(D%NIJT ,0,OORILAM), MERGE(D%NKT ,0,OORILAM),&
 MERGE(KSP+KCARB+KSOA ,0,OORILAM)), INTENT(IN) :: PMI
CHARACTER(LEN=4), INTENT(IN) :: HACTCCN
REAL, DIMENSION(D%NIJT, D%NKT, KRR), INTENT(IN) :: PRT
REAL, DIMENSION(D%NIJT, D%NKT, KRR), INTENT(INOUT) :: PRS
REAL, DIMENSION(D%NIJT, D%NKT, TNSV%NSV_LIMA), INTENT(IN) :: PSVT
REAL, DIMENSION(D%NIJT, D%NKT, TNSV%NSV_LIMA), INTENT(INOUT) :: PSVS
REAL, DIMENSION(D%NIJT, D%NKT), INTENT(INOUT) :: PTHS
LOGICAL, INTENT(IN) :: OCOMPUTE_SRC
REAL, DIMENSION(MERGE(D%NIJT,0,OCOMPUTE_SRC), MERGE(D%NKT,0,OCOMPUTE_SRC)),&
 INTENT(OUT) :: PSRCS
REAL, DIMENSION(D%NIJT, D%NKT), INTENT(OUT) :: PCLDFR
REAL, DIMENSION(D%NIJT, D%NKT), INTENT(OUT) :: PICEFR
REAL, DIMENSION(D%NIJT, D%NKT), INTENT(IN) :: PRC_MF
REAL, DIMENSION(D%NIJT, D%NKT), INTENT(IN) :: PRI_MF
REAL, DIMENSION(D%NIJT, D%NKT), INTENT(IN) :: PCF_MF
REAL, DIMENSION(D%NIJT), OPTIONAL, INTENT(IN) :: PRCRIAUTI
REAL, DIMENSION(D%NIJT), OPTIONAL, INTENT(IN) :: PRCRIAUTC
REAL, DIMENSION(D%NIJT), OPTIONAL, INTENT(IN) :: PICE_CLD_WGT
REAL, DIMENSION(D%NIJT,D%NKT), OPTIONAL, INTENT(IN) :: PWEIGHT_MF_CLOUD
REAL, DIMENSION(D%NIJT,D%NKT), OPTIONAL, INTENT(OUT) :: PHLC_HRC
REAL, DIMENSION(D%NIJT,D%NKT), OPTIONAL, INTENT(OUT) :: PHLC_HCF
REAL, DIMENSION(D%NIJT,D%NKT), OPTIONAL, INTENT(OUT) :: PHLI_HRI
REAL, DIMENSION(D%NIJT,D%NKT), OPTIONAL, INTENT(OUT) :: PHLI_HCF
REAL, DIMENSION(D%NIJT,D%NKT), OPTIONAL, INTENT(IN) :: PHLC_HRC_MF
REAL, DIMENSION(D%NIJT,D%NKT), OPTIONAL, INTENT(IN) :: PHLC_HCF_MF
REAL, DIMENSION(D%NIJT,D%NKT), OPTIONAL, INTENT(IN) :: PHLI_HRI_MF
REAL, DIMENSION(D%NIJT,D%NKT), OPTIONAL, INTENT(IN) :: PHLI_HCF_MF
END SUBROUTINE LIMA_ADJUST_SPLIT
END INTERFACE
END MODULE MODI_LIMA_ADJUST_SPLIT
!MNH_LIC Copyright 2013-2021 CNRS, Meteo-France and Universite Paul Sabatier
!MNH_LIC This is part of the Meso-NH software governed by the CeCILL-C licence
!MNH_LIC version 1. See LICENSE, CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt
!MNH_LIC for details. version 1.
!-----------------------------------------------------------------
!     ###########################################################################
SUBROUTINE LIMA_ADJUST_SPLIT(LIMAP, LIMAW, TNSV, D, CST, ICEP, NEBN, TURBN,     &
                             PARAMI, BUCONF, TBUDGETS, KBUDGETS,                &
                             KRR, HCONDENS, HLAMBDA3,                           &
                             KCARB, KSOA, KSP, ODUST, OSALT, OORILAM,           &
                             OSUBG_COND, OSIGMAS, PTSTEP, PSIGQSAT,             &
                             PRHODREF, PRHODJ, PEXNREF, PSIGS, OMFCONV, PMFCONV,&
                             PPABST, PZZ, PDTHRAD, PW_NU,                       &
                             PRT, PRS, PSVT, PSVS,                              &
                             HACTCCN, PAERO,PSOLORG, PMI,                       &
                             PTHS, OCOMPUTE_SRC, PSRCS, PCLDFR, PICEFR,         &
                             PRC_MF, PRI_MF, PCF_MF,                            &
                             PRCRIAUTI, PRCRIAUTC,                              &
                             PICE_CLD_WGT, PWEIGHT_MF_CLOUD,                    &
                             PHLC_HRC, PHLC_HCF, PHLI_HRI, PHLI_HCF,            &
                             PHLC_HRC_MF, PHLC_HCF_MF, PHLI_HRI_MF, PHLI_HCF_MF )
!     ###########################################################################
!
!!****  *MIMA_ADJUST* -  compute the fast microphysical sources 
!!
!!    PURPOSE
!!    -------
!!      The purpose of this routine is to compute the fast microphysical sources
!!      through an explict scheme and a saturation ajustement procedure.
!!
!!
!!**  METHOD
!!    ------
!!      Reisin et al.,    1996 for the explicit scheme when ice is present
!!      Langlois, Tellus, 1973 for the implict adjustment for the cloud water
!!      (refer also to book 1 of the documentation).
!!
!!      Computations are done separately for three cases :
!!        - ri>0 and rc=0
!!        - rc>0 and ri=0
!!        - ri>0 and rc>0
!!
!!
!!    EXTERNAL
!!    --------
!!      None
!!     
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!      Module MODD_CST
!!         XP00               ! Reference pressure
!!         XMD,XMV            ! Molar mass of dry air and molar mass of vapor
!!         XRD,XRV            ! Gaz constant for dry air, gaz constant for vapor
!!         XCPD,XCPV          ! Cpd (dry air), Cpv (vapor)
!!         XCL                ! Cl (liquid)
!!         XTT                ! Triple point temperature
!!         XLVTT              ! Vaporization heat constant
!!         XALPW,XBETAW,XGAMW ! Constants for saturation vapor 
!!                            !  pressure  function 
!!      Module MODD_BUDGET:
!!         NBUMOD 
!!         CBUTYPE
!!         LBU_RTH    
!!         LBU_RRV  
!!         LBU_RRC  
!!      Module MODD_LES : NCTR_LES,LTURB_LES,NMODNBR_LES
!!                        XNA declaration (cloud fraction as global var)
!!
!!    REFERENCE
!!    ---------
!!
!!      Book 1 and Book2 of documentation ( routine FAST_TERMS )
!!      Langlois, Tellus, 1973
!!
!!    AUTHOR
!!    ------
!!      E. Richard       * Laboratoire d'Aerologie*
!!      J.-M. Cohard     * Laboratoire d'Aerologie*
!!      J.-P. Pinty      * Laboratoire d'Aerologie*
!!      S.    Berthet    * Laboratoire d'Aerologie*
!!      B.    Vié        * Laboratoire d'Aerologie*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original             06/2021 forked from lima_adjust.f90 
!  P. Wautelet 23/07/2021: replace non-standard FLOAT function by REAL function
!  B. Vie         03/2022: Add option for 1-moment pristine ice
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_BUDGET,   ONLY: TBUDGETCONF_T, NBUDGET_TH, NBUDGET_RV,& 
                         NBUDGET_RC, NBUDGET_RI, NBUDGET_RV, NBUDGET_SV1, TBUDGETDATA_PTR
USE MODD_CST,            ONLY: CST_T
USE MODD_NSV,             ONLY: NSV_T
USE MODD_PARAM_LIMA, ONLY: PARAM_LIMA_T
USE MODD_PARAM_LIMA_WARM, ONLY : PARAM_LIMA_WARM_T
USE MODD_PARAM_ICE_n,    ONLY: PARAM_ICE_t
USE MODD_RAIN_ICE_PARAM_N,   ONLY: RAIN_ICE_PARAM_t
USE MODD_NEB_N,            ONLY: NEB_T
USE MODD_TURB_N,           ONLY: TURB_T
USE MODD_DIMPHYEX,         ONLY: DIMPHYEX_T
!
!
USE MODI_CONDENSATION, ONLY: CONDENSATION
USE MODE_LIMA_CCN_ACTIVATION, ONLY: LIMA_CCN_ACTIVATION
USE YOMHOOK, ONLY:LHOOK, DR_HOOK, JPHOOK
USE MODE_MSG,            ONLY: PRINT_MSG
USE MODD_IO,             ONLY: NVERB_FATAL
!
IMPLICIT NONE
!
!*       0.1   Declarations of dummy arguments :
!
!
TYPE(PARAM_LIMA_T),INTENT(IN)::LIMAP
TYPE(PARAM_LIMA_WARM_T),INTENT(IN)::LIMAW
TYPE(NSV_T),              INTENT(IN)    :: TNSV
TYPE(DIMPHYEX_T),         INTENT(IN)    :: D
TYPE(CST_T),              INTENT(IN)    :: CST
TYPE(RAIN_ICE_PARAM_t),   INTENT(IN)    :: ICEP
TYPE(NEB_T),              INTENT(IN)    :: NEBN
TYPE(TURB_T),             INTENT(IN)    :: TURBN
TYPE(PARAM_ICE_t),        INTENT(IN)    :: PARAMI
TYPE(TBUDGETCONF_T),      INTENT(IN)    :: BUCONF
TYPE(TBUDGETDATA_PTR), DIMENSION(KBUDGETS), INTENT(INOUT) :: TBUDGETS
INTEGER, INTENT(IN) :: KBUDGETS
!
INTEGER,                  INTENT(IN)   :: KRR        ! Number of moist variables
CHARACTER(LEN=80),        INTENT(IN)   :: HCONDENS
CHARACTER(LEN=4),         INTENT(IN)   :: HLAMBDA3   ! formulation for lambda3 coeff
LOGICAL,                  INTENT(IN)   :: OSUBG_COND ! Switch for Subgrid
                                                     ! Condensation
LOGICAL,                  INTENT(IN)   :: OSIGMAS    ! Switch for Sigma_s:
                                                     ! use values computed in CONDENSATION
                                                     ! or that from turbulence scheme
REAL,                     INTENT(IN)   :: PTSTEP     ! Time step
REAL, DIMENSION(D%NIJT),  INTENT(IN)   :: PSIGQSAT   ! coeff applied to qsat variance contribution
!
REAL, DIMENSION(D%NIJT, D%NKT),   INTENT(IN)   ::  PRHODREF  ! Dry density of the 
                                                             ! reference state
REAL, DIMENSION(D%NIJT, D%NKT),   INTENT(IN)   ::  PRHODJ    ! Dry density * Jacobian
REAL, DIMENSION(D%NIJT, D%NKT),   INTENT(IN)   ::  PEXNREF   ! Reference Exner function
REAL, DIMENSION(MERGE(D%NIJT,0,NEBN%LSUBG_COND), &
                MERGE(D%NKT,0,NEBN%LSUBG_COND)),   INTENT(IN)   ::  PSIGS     ! Sigma_s at time t
LOGICAL,                                  INTENT(IN)    ::  OMFCONV ! T to use PMFCONV
REAL, DIMENSION(MERGE(D%NIJT,0,OMFCONV), &
                MERGE(D%NKT,0,OMFCONV)),   INTENT(IN)   ::  PMFCONV   ! 
REAL, DIMENSION(D%NIJT, D%NKT),   INTENT(IN)   ::  PPABST    ! Absolute Pressure at t     
REAL, DIMENSION(D%NIJT, D%NKT),   INTENT(IN)   ::  PZZ       !     
REAL, DIMENSION(MERGE(D%NIJT,0,LIMAP%LACTIT),  &
                MERGE(D%NKT, 0,LIMAP%LACTIT)), INTENT(IN) :: PDTHRAD   ! Radiative temperature tendency
REAL, DIMENSION(D%NIJT, D%NKT),   INTENT(IN)    :: PW_NU     ! updraft velocity used for
INTEGER,                  INTENT(IN)    :: KCARB, KSOA, KSP ! for array size declarations
LOGICAL,                  INTENT(IN)    :: ODUST, OSALT, OORILAM
REAL, DIMENSION(D%NIJT, D%NKT ,TNSV%NSV), INTENT(INOUT) :: PAERO    ! Aerosol concentration
REAL, DIMENSION(MERGE(D%NIJT,0,OORILAM), &
                MERGE(D%NKT,0,OORILAM), &
                MERGE(KSOA,0,OORILAM)),   INTENT(IN) :: PSOLORG   ! [%] solubility fraction of soa
REAL, DIMENSION(MERGE(D%NIJT         ,0,OORILAM), &
                MERGE(D%NKT          ,0,OORILAM), &
                MERGE(KSP+KCARB+KSOA ,0,OORILAM)), INTENT(IN) :: PMI
CHARACTER(LEN=4),         INTENT(IN)    :: HACTCCN  ! kind of CCN activation
!
REAL, DIMENSION(D%NIJT, D%NKT, KRR), INTENT(IN)    :: PRT       ! m.r. at t
!
REAL, DIMENSION(D%NIJT, D%NKT, KRR), INTENT(INOUT) :: PRS       ! m.r. source
!
REAL, DIMENSION(D%NIJT, D%NKT, TNSV%NSV_LIMA), INTENT(IN)    :: PSVT ! Concentrations at time t
!
REAL, DIMENSION(D%NIJT, D%NKT, TNSV%NSV_LIMA), INTENT(INOUT) :: PSVS ! Concentration sources
!
REAL, DIMENSION(D%NIJT, D%NKT),   INTENT(INOUT) :: PTHS      ! Theta source
!
LOGICAL,                                      INTENT(IN)    :: OCOMPUTE_SRC ! T to comput PSRCS
REAL, DIMENSION(MERGE(D%NIJT,0,OCOMPUTE_SRC), &
                MERGE(D%NKT,0,OCOMPUTE_SRC)), INTENT(OUT)   :: PSRCS     ! Second-order flux
                                                                         ! s'rc'/2Sigma_s2 at time t+1
                                                                         ! multiplied by Lambda_3
REAL, DIMENSION(D%NIJT, D%NKT),     INTENT(OUT) :: PCLDFR    ! Cloud fraction          
REAL, DIMENSION(D%NIJT, D%NKT),     INTENT(OUT) :: PICEFR    ! Cloud fraction          
REAL, DIMENSION(D%NIJT, D%NKT),     INTENT(IN)  :: PRC_MF! Convective Mass Flux liquid mixing ratio
REAL, DIMENSION(D%NIJT, D%NKT),     INTENT(IN)  :: PRI_MF! Convective Mass Flux ice mixing ratio
REAL, DIMENSION(D%NIJT, D%NKT),     INTENT(IN)  :: PCF_MF! Convective Mass Flux Cloud fraction 
REAL, DIMENSION(D%NIJT),       OPTIONAL, INTENT(IN)   :: PRCRIAUTI ! SPP for microphysics
REAL, DIMENSION(D%NIJT),       OPTIONAL, INTENT(IN)   :: PRCRIAUTC ! SPP for microphysics
REAL, DIMENSION(D%NIJT),       OPTIONAL, INTENT(IN)   ::  PICE_CLD_WGT
REAL, DIMENSION(D%NIJT,D%NKT), OPTIONAL, INTENT(IN)    :: PWEIGHT_MF_CLOUD ! weight coefficient for the mass-flux cloud
REAL, DIMENSION(D%NIJT,D%NKT), OPTIONAL, INTENT(OUT)  ::  PHLC_HRC
REAL, DIMENSION(D%NIJT,D%NKT), OPTIONAL, INTENT(OUT)  ::  PHLC_HCF
REAL, DIMENSION(D%NIJT,D%NKT), OPTIONAL, INTENT(OUT)  ::  PHLI_HRI
REAL, DIMENSION(D%NIJT,D%NKT), OPTIONAL, INTENT(OUT)  ::  PHLI_HCF
REAL, DIMENSION(D%NIJT,D%NKT), OPTIONAL, INTENT(IN)   ::  PHLC_HRC_MF
REAL, DIMENSION(D%NIJT,D%NKT), OPTIONAL, INTENT(IN)   ::  PHLC_HCF_MF
REAL, DIMENSION(D%NIJT,D%NKT), OPTIONAL, INTENT(IN)   ::  PHLI_HRI_MF
REAL, DIMENSION(D%NIJT,D%NKT), OPTIONAL, INTENT(IN)   ::  PHLI_HCF_MF
!
!
!*       0.2   Declarations of local variables :
!
! 3D Microphysical variables
REAL, DIMENSION(D%NIJT,D%NKT) &
                         :: ZTHT,        &
                            ZRVT,        & ! Water vapor m.r. at t
                            ZRCT,        & ! Cloud water m.r. at t
                            ZRRT,        & ! Rain water m.r. at t
                            ZRIT,        & ! Cloud ice  m.r. at t
!
                            ZRVS,        & ! Water vapor m.r. source
                            ZRCS,        & ! Cloud water m.r. source
                            ZRRS,        & ! Rain water m.r. source
                            ZRIS,        & ! Cloud ice  m.r. source
                            ZRSS,        & ! Aggregate  m.r. source
                            ZRGS,        & ! Graupel    m.r. source
                            ZRHS,        & ! Hail       m.r. source
!
                            ZCCT,        & ! Cloud water conc. at t
!
                            ZCCS,        & ! Cloud water C. source
                            ZCIS,        & ! Cloud water C. source
                            ZMAS           ! Mass of scavenged AP
!
REAL, DIMENSION(:,:,:), ALLOCATABLE &
                         :: ZNFS,        & ! Free      CCN C. source
                            ZNAS,        & ! Activated CCN C. source
                            ZNFT,        & ! Free      CCN C.
                            ZNAT,        & ! Activated CCN C.
                            ZIFS,        &
                            ZINS,        &
                            ZNIS
!
REAL, DIMENSION(D%NIJT,D%NKT) &
                         :: ZEXNS,&      ! guess of the Exner function at t+1
                            ZT, ZT2,  &      ! guess of the temperature at t+1
                            ZCPH, &      ! guess of the CPh for the mixing
                            ZW,   &
                            ZZW1,  &
                            ZZW2,  &
                            ZLV,  &      ! guess of the Lv at t+1
                            ZLS,  &      ! guess of the Ls at t+1
                            ZMASK,&
                            ZRV, ZRV2,ZRV_IN,  &
                            ZRC, ZRC2,ZRC_IN,  &
                            ZRI, ZRI_IN,  &
                            Z_SIGS, Z_SRCS, &
                            ZW_MF, &
                            ZCND, ZS, ZVEC1, ZDUM, &
                            ZWKBUD, &
                            ZWTOT, &
                            ZWR, ZWS, ZWG
!
REAL, DIMENSION(D%NIJT) :: ZSIGQSAT
INTEGER, DIMENSION(D%NIJT,D%NKT) :: IVEC1
INTEGER                           :: ISIZE
LOGICAL                           :: G_SIGMAS, GUSERI
REAL, DIMENSION(:), ALLOCATABLE   :: ZRTMIN
REAL, DIMENSION(:), ALLOCATABLE   :: ZCTMIN
REAL :: ZW1, ZW2, ZCRIAUT
!
INTEGER :: IDX
INTEGER :: II, IK, IL
INTEGER                           :: IMOD, IMOD_IMM
!
INTEGER :: ISV_LIMA_NC
INTEGER :: ISV_LIMA_CCN_FREE
INTEGER :: ISV_LIMA_CCN_ACTI
INTEGER :: ISV_LIMA_NI
INTEGER :: ISV_LIMA_IFN_FREE
INTEGER :: ISV_LIMA_IFN_NUCL
INTEGER :: ISV_LIMA_IMM_NUCL
INTEGER :: ISV_LIMA_SCAVMASS
!
REAL, DIMENSION(D%NIJT)  :: ZXACRIAUTI, ZXBCRIAUTI
!
LOGICAL :: LLHLC_H, LLHLI_H
!
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
!
!*       1.     PRELIMINARIES
!               -------------
!
IF (LHOOK) CALL DR_HOOK('LIMA_ADJUST_SPLIT', 0, ZHOOK_HANDLE)
!
IF (LIMAP%CSUBG_AUCV_RC=='ADJU' .AND. .NOT. (PRESENT(PHLC_HRC) .AND. PRESENT(PHLC_HCF))) THEN
  CALL PRINT_MSG(NVERB_FATAL, 'GEN', 'LIMA_ADJUST_SPLIT', &
                 & 'WITH CSUBG_AUCV_RC=ADJU PHLC_HRC AND PHLC_HCF MUST BE PRESENT IN LIMA_ADJUST_SPLIT')
END IF
IF (LIMAP%CSUBG_AUCV_RI=='ADJU' .AND. .NOT. (PRESENT(PHLI_HRI) .AND. PRESENT(PHLI_HCF))) THEN
  CALL PRINT_MSG(NVERB_FATAL, 'GEN', 'LIMA_ADJUST_SPLIT', &
                 & 'WITH CSUBG_AUCV_RI=ADJU PHLI_HRI AND PHLI_HCF MUST BE PRESENT IN LIMA_ADJUST_SPLIT')
END IF
!
ISV_LIMA_NC       = TNSV%NSV_LIMA_NC       - TNSV%NSV_LIMA_BEG + 1
ISV_LIMA_CCN_FREE = TNSV%NSV_LIMA_CCN_FREE - TNSV%NSV_LIMA_BEG + 1
ISV_LIMA_CCN_ACTI = TNSV%NSV_LIMA_CCN_ACTI - TNSV%NSV_LIMA_BEG + 1
ISV_LIMA_NI       = TNSV%NSV_LIMA_NI       - TNSV%NSV_LIMA_BEG + 1
ISV_LIMA_IFN_FREE = TNSV%NSV_LIMA_IFN_FREE - TNSV%NSV_LIMA_BEG + 1
ISV_LIMA_IFN_NUCL = TNSV%NSV_LIMA_IFN_NUCL - TNSV%NSV_LIMA_BEG + 1
ISV_LIMA_IMM_NUCL = TNSV%NSV_LIMA_IMM_NUCL - TNSV%NSV_LIMA_BEG + 1
ISV_LIMA_SCAVMASS = TNSV%NSV_LIMA_SCAVMASS - TNSV%NSV_LIMA_BEG + 1
!
!Coefficients of the cirrus law for the (possibly perturbed) ice autoconversion threshold
IF (PARAMI%LCRIAUTI) THEN
  IF(PRESENT(PRCRIAUTI)) THEN
    CALL CRIAUTI(PRCRIAUTI(D%NIJB:D%NIJE), ICEP%XT0CRIAUTI, ZXACRIAUTI(D%NIJB:D%NIJE), ZXBCRIAUTI(D%NIJB:D%NIJE))
  ELSE
    CALL CRIAUTI(ICEP%XCRIAUTI, ICEP%XT0CRIAUTI, ZXACRIAUTI(D%NIJB:D%NIJE), ZXBCRIAUTI(D%NIJB:D%NIJE))
  ENDIF
ELSE
  ZXACRIAUTI(D%NIJB:D%NIJE)=PARAMI%XACRIAUTI_NAM
  ZXBCRIAUTI(D%NIJB:D%NIJE)=PARAMI%XBCRIAUTI_NAM
ENDIF
!
ISIZE = SIZE(LIMAP%XRTMIN)
ALLOCATE(ZRTMIN(ISIZE))
ZRTMIN(:) = LIMAP%XRTMIN(:) / PTSTEP
ISIZE = SIZE(LIMAP%XCTMIN)
ALLOCATE(ZCTMIN(ISIZE))
ZCTMIN(:) = LIMAP%XCTMIN(:) / PTSTEP
!
! Prepare 3D water mixing ratios
!
ZTHT(:,:)=0.
ZTHT(D%NIJB:D%NIJE,:) = PTHS(D%NIJB:D%NIJE,:)*PTSTEP
!
ZRVT(:,:) = 0.
ZRVS(:,:) = 0.
ZRCT(:,:) = 0.
ZRCS(:,:) = 0.
ZRRT(:,:) = 0.
ZRRS(:,:) = 0.
ZRIT(:,:) = 0.
ZRIS(:,:) = 0.
ZRSS(:,:) = 0.
ZRGS(:,:) = 0.
ZRHS(:,:) = 0.
!
ZRVT(D%NIJB:D%NIJE,:) = PRS(D%NIJB:D%NIJE,:,1)*PTSTEP
ZRVS(D%NIJB:D%NIJE,:) = PRS(D%NIJB:D%NIJE,:,1)
!
IF ( KRR .GE. 2 ) ZRCT(D%NIJB:D%NIJE,:) = PRS(D%NIJB:D%NIJE,:,2)*PTSTEP
IF ( KRR .GE. 2 ) ZRCS(D%NIJB:D%NIJE,:) = PRS(D%NIJB:D%NIJE,:,2)
IF ( KRR .GE. 3 ) ZRRT(D%NIJB:D%NIJE,:) = PRT(D%NIJB:D%NIJE,:,3) 
IF ( KRR .GE. 3 ) ZRRS(D%NIJB:D%NIJE,:) = PRS(D%NIJB:D%NIJE,:,3)
IF ( KRR .GE. 4 ) ZRIT(D%NIJB:D%NIJE,:) = PRT(D%NIJB:D%NIJE,:,4)
IF ( KRR .GE. 4 ) ZRIS(D%NIJB:D%NIJE,:) = PRS(D%NIJB:D%NIJE,:,4) 
IF ( KRR .GE. 5 ) ZRSS(D%NIJB:D%NIJE,:) = PRS(D%NIJB:D%NIJE,:,5) 
IF ( KRR .GE. 6 ) ZRGS(D%NIJB:D%NIJE,:) = PRS(D%NIJB:D%NIJE,:,6)
IF ( KRR .GE. 7 ) ZRHS(D%NIJB:D%NIJE,:) = PRS(D%NIJB:D%NIJE,:,7)
!
! Prepare 3D number concentrations
ZCCT(:,:) = 0.
ZCCS(:,:) = 0.
ZCIS(:,:) = 0.
!
IF ( LIMAP%NMOM_C.GE.2 ) ZCCT(D%NIJB:D%NIJE,:) = PSVS(D%NIJB:D%NIJE,:,ISV_LIMA_NC)*PTSTEP
IF ( LIMAP%NMOM_C.GE.2 ) ZCCS(D%NIJB:D%NIJE,:) = PSVS(D%NIJB:D%NIJE,:,ISV_LIMA_NC)
IF ( LIMAP%NMOM_I.GE.2 ) ZCIS(D%NIJB:D%NIJE,:) = PSVS(D%NIJB:D%NIJE,:,ISV_LIMA_NI)
!
IF ( LIMAP%LSCAV .AND. LIMAP%LAERO_MASS ) ZMAS(D%NIJB:D%NIJE,:) = PSVS(D%NIJB:D%NIJE,:,ISV_LIMA_SCAVMASS)
! 
IF ( LIMAP%NMOM_C.GE.1 .AND. LIMAP%NMOD_CCN.GE.1 ) THEN
   ALLOCATE( ZNFS(D%NIJT,D%NKT,LIMAP%NMOD_CCN) )
   ALLOCATE( ZNAS(D%NIJT,D%NKT,LIMAP%NMOD_CCN) )
   ALLOCATE( ZNFT(D%NIJT,D%NKT,LIMAP%NMOD_CCN) )
   ALLOCATE( ZNAT(D%NIJT,D%NKT,LIMAP%NMOD_CCN) )
   ZNFS(D%NIJB:D%NIJE,:,:) = PSVS(D%NIJB:D%NIJE,:,ISV_LIMA_CCN_FREE:ISV_LIMA_CCN_FREE+LIMAP%NMOD_CCN-1)
   ZNAS(D%NIJB:D%NIJE,:,:) = PSVS(D%NIJB:D%NIJE,:,ISV_LIMA_CCN_ACTI:ISV_LIMA_CCN_ACTI+LIMAP%NMOD_CCN-1)
   ZNFT(D%NIJB:D%NIJE,:,:) = PSVS(D%NIJB:D%NIJE,:,ISV_LIMA_CCN_FREE:ISV_LIMA_CCN_FREE+LIMAP%NMOD_CCN-1)*PTSTEP
   ZNAT(D%NIJB:D%NIJE,:,:) = PSVS(D%NIJB:D%NIJE,:,ISV_LIMA_CCN_ACTI:ISV_LIMA_CCN_ACTI+LIMAP%NMOD_CCN-1)*PTSTEP
END IF
IF ( LIMAP%NMOM_I.GE.1 .AND. LIMAP%NMOD_IFN.GE.1 ) THEN
   ALLOCATE( ZIFS(D%NIJT,D%NKT,LIMAP%NMOD_IFN) )
   ALLOCATE( ZINS(D%NIJT,D%NKT,LIMAP%NMOD_IFN) )
   ZIFS(D%NIJB:D%NIJE,:,:) = PSVS(D%NIJB:D%NIJE,:,ISV_LIMA_IFN_FREE:ISV_LIMA_IFN_FREE+LIMAP%NMOD_IFN-1)
   ZINS(D%NIJB:D%NIJE,:,:) = PSVS(D%NIJB:D%NIJE,:,ISV_LIMA_IFN_NUCL:ISV_LIMA_IFN_NUCL+LIMAP%NMOD_IFN-1)
END IF
IF ( LIMAP%NMOM_I.GE.1 .AND. LIMAP%NMOD_IFN.GE.1 .AND. LIMAP%NMOD_IMM.GE.1) THEN
   ALLOCATE( ZNIS(D%NIJT,D%NKT,LIMAP%NMOD_IMM) )
   ZNIS(D%NIJB:D%NIJE,:,:) = PSVS(D%NIJB:D%NIJE,:,ISV_LIMA_IMM_NUCL:ISV_LIMA_IMM_NUCL+LIMAP%NMOD_IMM-1)
END IF
!
! Initialize budgets
!
IF ( BUCONF%LBU_ENABLE ) then
  IF ( BUCONF%LBUDGET_TH ) ZWKBUD(:,:) = PTHS(:,:) * PRHODJ(:,:)
  IF ( BUCONF%LBUDGET_TH ) CALL TBUDGETS(NBUDGET_TH)%PTR%INIT_PHY(D, 'CEDS', ZWKBUD )
  IF ( BUCONF%LBUDGET_RV ) ZWKBUD(:,:) = ZRVS(:,:) * PRHODJ(:,:)
  IF ( BUCONF%LBUDGET_RV ) CALL TBUDGETS(NBUDGET_RV)%PTR%INIT_PHY(D, 'CEDS', ZWKBUD )
  IF ( BUCONF%LBUDGET_RC ) ZWKBUD(:,:) = ZRCS(:,:) * PRHODJ(:,:)
  IF ( BUCONF%LBUDGET_RC ) CALL TBUDGETS(NBUDGET_RC)%PTR%INIT_PHY(D, 'CEDS', ZWKBUD )
  !Remark: ZRIS is not modified but source term kept for better coherence with lima_adjust and lima_notadjust
  IF ( BUCONF%LBUDGET_RI ) ZWKBUD(:,:) = ZRIS(:,:) * PRHODJ(:,:)
  IF ( BUCONF%LBUDGET_RI ) CALL TBUDGETS(NBUDGET_RI)%PTR%INIT_PHY(D, 'CEDS', ZWKBUD )
  IF ( BUCONF%LBUDGET_SV ) then
    IF ( LIMAP%NMOM_C.GE.2) ZWKBUD(:,:) = ZCCS(:,:) * PRHODJ(:,:)
    IF ( LIMAP%NMOM_C.GE.2) &
      CALL TBUDGETS(NBUDGET_SV1 - 1 + TNSV%NSV_LIMA_NC)%PTR%INIT_PHY(D, 'CEDS', ZWKBUD )
    IF ( LIMAP%LSCAV .AND. LIMAP%LAERO_MASS ) ZWKBUD(:,:) = ZMAS(:,:) * PRHODJ(:,:)
    IF ( LIMAP%LSCAV .AND. LIMAP%LAERO_MASS ) &
      CALL TBUDGETS(NBUDGET_SV1 - 1 + TNSV%NSV_LIMA_SCAVMASS)%PTR%INIT_PHY(D, 'CEDS', ZWKBUD )
    IF ( LIMAP%NMOM_C.GE.1 ) then
      DO IL = 1, LIMAP%NMOD_CCN
        IDX = NBUDGET_SV1 - 1 + TNSV%NSV_LIMA_CCN_FREE - 1 + IL
        ZWKBUD(:,:) = ZNFS(:,:, IL) * PRHODJ(:,:)
        CALL TBUDGETS(IDX)%PTR%INIT_PHY(D, 'CEDS', ZWKBUD )
        IDX = NBUDGET_SV1 - 1 + TNSV%NSV_LIMA_CCN_ACTI - 1 + IL
        ZWKBUD(:,:) = ZNAS(:,:, IL) * PRHODJ(:,:)
        CALL TBUDGETS(IDX)%PTR%INIT_PHY(D, 'CEDS', ZWKBUD )
      END DO
    END IF
  END IF
END IF
!
!-------------------------------------------------------------------------------
!
!
!*       2.     CONDENSATION
!               ------------
!
!
WHERE ( ZRVS(D%NIJB:D%NIJE,:)+ZRCS(D%NIJB:D%NIJE,:)+ZRIS(D%NIJB:D%NIJE,:) < 0.)
  ZRVS(D%NIJB:D%NIJE,:) = -  ZRCS(D%NIJB:D%NIJE,:) - ZRIS(D%NIJB:D%NIJE,:)
END WHERE
!
ZEXNS(D%NIJB:D%NIJE,:) = ( PPABST(D%NIJB:D%NIJE,:) / CST%XP00 ) ** (CST%XRD/CST%XCPD)  
!
ZT(D%NIJB:D%NIJE,:) = ( PTHS(D%NIJB:D%NIJE,:) * PTSTEP ) * ZEXNS(D%NIJB:D%NIJE,:)
ZT2(D%NIJB:D%NIJE,:) = ZT(D%NIJB:D%NIJE,:)
ZCPH(D%NIJB:D%NIJE,:) = CST%XCPD + CST%XCPV  *PTSTEP*   ZRVS(D%NIJB:D%NIJE,:)                     &
     + CST%XCL *PTSTEP* ( ZRCS(D%NIJB:D%NIJE,:) + ZRRS(D%NIJB:D%NIJE,:) )                         &
     + CST%XCI *PTSTEP* ( ZRIS(D%NIJB:D%NIJE,:) + ZRSS(D%NIJB:D%NIJE,:) + ZRGS(D%NIJB:D%NIJE,:) + ZRHS(D%NIJB:D%NIJE,:) )
ZLV(D%NIJB:D%NIJE,:) = CST%XLVTT + ( CST%XCPV - CST%XCL ) * ( ZT(D%NIJB:D%NIJE,:) -CST%XTT )
ZLS(D%NIJB:D%NIJE,:) = CST%XLSTT + ( CST%XCPV - CST%XCI ) * ( ZT(D%NIJB:D%NIJE,:) -CST%XTT )
!
IF (LIMAP%LADJ) THEN
   ZRV_IN=ZRVS*PTSTEP
   ZRC_IN=ZRCS*PTSTEP
   IF (LIMAP%NMOM_I.EQ.1) THEN
      ZRI_IN=ZRIS*PTSTEP
      GUSERI=.TRUE.
   ELSE
      ZRI_IN=0.
      GUSERI=.FALSE.
   END IF
   IF (OSUBG_COND) THEN
      Z_SIGS=PSIGS
      G_SIGMAS=OSIGMAS
      ZSIGQSAT=PSIGQSAT
   ELSE
      ZSIGQSAT=0.
      Z_SIGS=0.
      G_SIGMAS=.TRUE.
   END IF
   !
   ZWR=ZRRS*PTSTEP
   ZWS=ZRSS*PTSTEP
   ZWG=ZRGS*PTSTEP
   CALL CONDENSATION(D, CST, ICEP, NEBN, TURBN,                              &
        'S', HCONDENS, HLAMBDA3,                                             &
        PPABST, PZZ, PRHODREF, ZT, ZRV_IN, ZRV, ZRC_IN, ZRC, ZRI_IN, ZRI,    &
        ZWR, ZWS, ZWG, &
        Z_SIGS, .FALSE., PMFCONV, PCLDFR, Z_SRCS, GUSERI, G_SIGMAS, .FALSE., &
        ZDUM, ZDUM, ZDUM, ZDUM, ZDUM,                                        &
        ZSIGQSAT, PLV=ZLV, PLS=ZLS, PCPH=ZCPH,                               &
        PHLC_HRC=PHLC_HRC, PHLC_HCF=PHLC_HCF, PHLI_HRI=PHLI_HRI, PHLI_HCF=PHLI_HCF,&
        PICE_CLD_WGT=PICE_CLD_WGT,                                     &
        PRCRIAUTI=PRCRIAUTI, PRCRIAUTC=PRCRIAUTC,                      &
        PXACRIAUTI=ZXACRIAUTI, PXBCRIAUTI=ZXBCRIAUTI )
   !
   IF (NEBN%LSUBG_COND) THEN
      PSRCS(D%NIJB:D%NIJE,:)=Z_SRCS(D%NIJB:D%NIJE,:)
   ENDIF
   IF (NEBN%LSUBG_COND .AND. LIMAP%NMOM_C.GE.2 .AND. LIMAP%LACTI) THEN
      ZW_MF=0.
      ZWTOT=PW_NU+ZW_MF
      ZRV2(D%NIJB:D%NIJE,:)=ZRVT(D%NIJB:D%NIJE,:)
      ZRC2(D%NIJB:D%NIJE,:)=ZRCT(D%NIJB:D%NIJE,:)
      CALL LIMA_CCN_ACTIVATION (LIMAP, LIMAW, TNSV, D, CST, NEBN,&
           KCARB, KSOA, KSP, ODUST, OSALT, OORILAM,              &
           PRHODREF, PEXNREF, PPABST, ZT2, PDTHRAD, ZWTOT, &
           PAERO,PSOLORG, PMI,  HACTCCN,                         &
           ZTHT, ZRV2, ZRC2, ZCCT, ZRRT, ZNFT, ZNAT,             &
           PCLDFR                                                )      
   END IF
   !
   ! Compute the variation of mixing ratio from condensation
   DO IK=D%NKTB,D%NKTE
      DO II=D%NIJB,D%NIJE
         IF (LIMAP%NMOM_C.GE.1) THEN
            ZW1 = (ZRC(II,IK) - ZRC_IN(II,IK)) / PTSTEP
            IF( ZW1 < 0.0 ) THEN
               ZW1 = MAX ( ZW1, -ZRCS(II,IK) )
            ELSE
               ZW1 = MIN ( ZW1,  ZRVS(II,IK) )
            ENDIF
            ZRVS(II,IK) = ZRVS(II,IK) - ZW1
            ZRCS(II,IK) = ZRCS(II,IK) + ZW1
            PTHS(II,IK) = PTHS(II,IK) +        &
                 ZW1 * ZLV(II,IK) / (ZCPH(II,IK) * PEXNREF(II,IK))
            ! ZCCS only includes contribution from PCLDFR out of condensation so far
            IF (LIMAP%NMOM_C.GE.2) ZCCS(II,IK)=ZCCT(II,IK) / PTSTEP
            IF (LIMAP%NMOD_CCN.GE.1) ZNFS(II,IK,:) = ZNFT(II,IK,:) / PTSTEP
            IF (LIMAP%NMOD_CCN.GE.1) ZNAS(II,IK,:) = ZNAT(II,IK,:) / PTSTEP
         END IF
         IF (LIMAP%NMOM_I.EQ.1) THEN
            PICEFR(II,IK)=PCLDFR(II,IK)
            ZW2 = (ZRI(II,IK) - ZRI_IN(II,IK)) / PTSTEP
            IF( ZW2 < 0.0 ) THEN
               ZW2 = MAX ( ZW2, -ZRIS(II,IK) )
            ELSE
               ZW2 = MIN ( ZW2,  ZRVS(II,IK) )
            ENDIF
            ZRVS(II,IK) = ZRVS(II,IK) - ZW2
            ZRIS(II,IK) = ZRIS(II,IK) + ZW2
            PTHS(II,IK) = PTHS(II,IK) +        &
                 ZW2 * ZLS(II,IK) / (ZCPH(II,IK) * PEXNREF(II,IK))
         END IF
      END DO
   END DO
   !
   ! Compute the cloud fraction
   IF ( .NOT. NEBN%LSUBG_COND ) THEN
      WHERE (ZRCS(D%NIJB:D%NIJE,:) + ZRIS(D%NIJB:D%NIJE,:) > 1.E-12 / PTSTEP)
         PCLDFR(D%NIJB:D%NIJE,:)  = 1.
      ELSEWHERE
         PCLDFR(D%NIJB:D%NIJE,:)  = 0. 
      ENDWHERE
      IF ( SIZE(PSRCS,2) /= 0 ) THEN
         WHERE (ZRCS(D%NIJB:D%NIJE,:) + ZRIS(D%NIJB:D%NIJE,:) > 1.E-12 / PTSTEP)
            PSRCS(D%NIJB:D%NIJE,:)  = 1.
         ELSEWHERE
            PSRCS(D%NIJB:D%NIJE,:)  = 0.
         ENDWHERE
      END IF
   ELSE
      ! Apply a ponderation between condensation and mass flux cloud
      ! The high/low cloud arrays are only filled if the mass flux contributions are present
      LLHLC_H=PRESENT(PHLC_HRC).AND.PRESENT(PHLC_HCF).AND.PRESENT(PHLC_HRC_MF).AND.PRESENT(PHLC_HCF_MF)
      LLHLI_H=PRESENT(PHLI_HRI).AND.PRESENT(PHLI_HCF).AND.PRESENT(PHLI_HRI_MF).AND.PRESENT(PHLI_HCF_MF)
      DO IK=D%NKTB,D%NKTE
         DO II=D%NIJB,D%NIJE
            ZRC(II,IK)=ZRC(II,IK)*(1.-PWEIGHT_MF_CLOUD(II,IK))
            ZRI(II,IK)=ZRI(II,IK)*(1.-PWEIGHT_MF_CLOUD(II,IK))
            PCLDFR(II,IK)=PCLDFR(II,IK)*(1.-PWEIGHT_MF_CLOUD(II,IK))
            IF (OCOMPUTE_SRC) THEN
               PSRCS(II,IK)=PSRCS(II,IK)*(1.-PWEIGHT_MF_CLOUD(II,IK))
            ENDIF
            IF(LLHLC_H) THEN
               PHLC_HRC(II,IK)=PHLC_HRC(II,IK)*(1.-PWEIGHT_MF_CLOUD(II,IK))
               PHLC_HCF(II,IK)=PHLC_HCF(II,IK)*(1.-PWEIGHT_MF_CLOUD(II,IK))
            ENDIF
            IF(LLHLI_H) THEN
               PHLI_HRI(II,IK)=PHLI_HRI(II,IK)*(1.-PWEIGHT_MF_CLOUD(II,IK))
               PHLI_HCF(II,IK)=PHLI_HCF(II,IK)*(1.-PWEIGHT_MF_CLOUD(II,IK))
            ENDIF
         ENDDO
      ENDDO
      ! compute the mass flux scheme cloud contribution with option 'BIGA' (see ice_adjust to implement other options)
      DO IK=D%NKTB,D%NKTE
         DO II=D%NIJB,D%NIJE
            ZW1=PRC_MF(II,IK)/PTSTEP
            ZW2=0.
            IF (LIMAP%NMOM_I.EQ.1) ZW2=PRI_MF(II,IK)/PTSTEP
            IF(ZW1+ZW2>ZRVS(II,IK)) THEN
               ZW1=ZW1*ZRVS(II,IK)/(ZW1+ZW2)
               ZW2=ZRVS(II,IK)-ZW1
            ENDIF
            PCLDFR(II,IK)=MIN(1.,PCLDFR(II,IK)+PCF_MF(II,IK))
            ZRVS(II,IK)=ZRVS(II,IK)-(ZW1+ZW2)
            ZRCS(II,IK)=ZRCS(II,IK)+ZW1
            IF (LIMAP%NMOM_I.EQ.1) ZRIS(II,IK)=ZRIS(II,IK)+ZW2
            PTHS(II,IK) = PTHS(II,IK) + &
                    (ZW1 * ZLV(II,IK) + ZW2 * ZLS(II,IK)) / ZCPH(II,IK) / PEXNREF(II,IK)
      !
            IF(LLHLC_H) THEN
               ZCRIAUT=LIMAP%XCRIAUTC/PRHODREF(II,IK)
               PHLC_HCF(II,IK)=MIN(1., PHLC_HCF(II,IK)+PHLC_HCF_MF(II,IK))
               PHLC_HRC(II,IK)=PHLC_HRC(II,IK)+PHLC_HRC_MF(II,IK)
            END IF
            IF(LLHLI_H) THEN
               ZCRIAUT=MIN(LIMAP%XCRIAUTI,10**(LIMAP%XACRIAUTI*(ZT(II,IK)-CST%XTT)+LIMAP%XBCRIAUTI))
               PHLI_HCF(II,IK)=MIN(1., PHLI_HCF(II,IK)+PHLI_HCF_MF(II,IK))
               PHLI_HRI(II,IK)=PHLI_HRI(II,IK)+PHLI_HRI_MF(II,IK)
            ENDIF
         END DO
      END DO
   END IF
   !
ELSE
   DO II=D%NIJB, D%NIJE
      DO IK=1,SIZE(ZRCS,2)
         IF (ZRCS(II,IK).GE.LIMAP%XRTMIN(2) .AND. ZCCS(II,IK).GE.LIMAP%XCTMIN(2)) THEN
            ZVEC1(II,IK) = MAX( 1.0001, MIN( FLOAT(LIMAW%NAHEN)-0.0001, LIMAW%XAHENINTP1 * ZT(II,IK) + LIMAW%XAHENINTP2 ) )
            IVEC1(II,IK) = INT( ZVEC1(II,IK) )
            ZVEC1(II,IK) = ZVEC1(II,IK) - FLOAT( IVEC1(II,IK) )
            ZW(II,IK) = EXP( CST%XALPW - CST%XBETAW/ZT(II,IK) - CST%XGAMW*LOG(ZT(II,IK) ) ) ! es_w
            ZW(II,IK) = CST%XMV / CST%XMD * ZW(II,IK) / ( PPABST(II,IK)-ZW(II,IK) ) 
            ZS(II,IK) = ZRVS(II,IK)*PTSTEP / ZW(II,IK) - 1.
            ZW(II,IK) = ZCCS(II,IK)*PTSTEP/(LIMAW%XLBC*ZCCS(II,IK)/ZRCS(II,IK))**LIMAW%XLBEXC
            ZZW2(II,IK) = LIMAW%XAHENG3(IVEC1(II,IK)+1)*ZVEC1(II,IK)-LIMAW%XAHENG3(IVEC1(II,IK))*(ZVEC1(II,IK)-1.)
            ZCND(II,IK) = 2.*3.14*1000.*ZZW2(II,IK)*ZS(II,IK)*ZW(II,IK)
            IF(ZCND(II,IK).LE.0.) THEN
               ZCND(II,IK) = MAX ( ZCND(II,IK), -ZRCS(II,IK) )
            ELSE
               ZCND(II,IK) = MIN ( ZCND(II,IK),  ZRVS(II,IK) )
            END IF
            ZRVS(II,IK) = ZRVS(II,IK) - ZCND(II,IK)
            ZRCS(II,IK) = ZRCS(II,IK) + ZCND(II,IK)
            PTHS(II,IK) = PTHS(II,IK) + ZCND(II,IK) * ZLV(II,IK) / (ZCPH(II,IK) * PEXNREF(II,IK))
         END IF
      END DO
   END DO
END IF
!
!
!-------------------------------------------------------------------------------
!
!*       4.     REMOVE SMALL NUMBERS OF DROPLETS
!               --------------------------------
!
IF (LIMAP%NMOM_C .GE. 2) THEN
   ZMASK(D%NIJB:D%NIJE,:) = 0.0
   ZW(D%NIJB:D%NIJE,:) = 0.
   WHERE (ZRCS(D%NIJB:D%NIJE,:) <= ZRTMIN(2) .OR. ZCCS(D%NIJB:D%NIJE,:) <=0.) 
      ZRVS(D%NIJB:D%NIJE,:) = ZRVS(D%NIJB:D%NIJE,:) + ZRCS(D%NIJB:D%NIJE,:) 
      PTHS(D%NIJB:D%NIJE,:) = PTHS(D%NIJB:D%NIJE,:) - ZRCS(D%NIJB:D%NIJE,:)*ZLV(D%NIJB:D%NIJE,:) &
        & /(ZCPH(D%NIJB:D%NIJE,:)*ZEXNS(D%NIJB:D%NIJE,:))
      ZRCS(D%NIJB:D%NIJE,:) = 0.0
      ZW(D%NIJB:D%NIJE,:)   = MAX(ZCCS(D%NIJB:D%NIJE,:),0.)
      ZCCS(D%NIJB:D%NIJE,:) = 0.0
      PCLDFR(D%NIJB:D%NIJE,:) = 0.
   END WHERE
   !
   ZZW1(D%NIJB:D%NIJE,:) = 0.
   IF (LIMAP%NMOD_CCN.GE.1) ZZW1(D%NIJB:D%NIJE,:) = SUM(ZNAS(D%NIJB:D%NIJE,:,:),DIM=3)
   ZW (D%NIJB:D%NIJE,:) = MIN( ZW(D%NIJB:D%NIJE,:), ZZW1(D%NIJB:D%NIJE,:) )
   ZZW2(D%NIJB:D%NIJE,:) = 0.
   WHERE ( ZW(D%NIJB:D%NIJE,:) > 0. )
      ZMASK(D%NIJB:D%NIJE,:) = 1.0
      ZZW2(D%NIJB:D%NIJE,:) = ZW(D%NIJB:D%NIJE,:) / ZZW1(D%NIJB:D%NIJE,:)
   ENDWHERE
   !
   IF (LIMAP%NMOD_CCN.GE.1) THEN
      DO IMOD = 1, LIMAP%NMOD_CCN
         ZNFS(D%NIJB:D%NIJE,:,IMOD) = ZNFS(D%NIJB:D%NIJE,:,IMOD) +                           &
              ZMASK(D%NIJB:D%NIJE,:) * ZNAS(D%NIJB:D%NIJE,:,IMOD) * ZZW2(D%NIJB:D%NIJE,:)
         ZNAS(D%NIJB:D%NIJE,:,IMOD) = ZNAS(D%NIJB:D%NIJE,:,IMOD) -                           &
              ZMASK(D%NIJB:D%NIJE,:) * ZNAS(D%NIJB:D%NIJE,:,IMOD) * ZZW2(D%NIJB:D%NIJE,:)
         ZNAS(D%NIJB:D%NIJE,:,IMOD) = MAX( 0.0 , ZNAS(D%NIJB:D%NIJE,:,IMOD) )
      ENDDO
   END IF
   IF (LIMAP%LSCAV .AND. LIMAP%LAERO_MASS) ZMAS(D%NIJB:D%NIJE,:) = ZMAS(D%NIJB:D%NIJE,:) * (1-ZMASK(D%NIJB:D%NIJE,:))
END IF
!
!-------------------------------------------------------------------------------
!
!*       5.     REMOVE SMALL NUMBERS OF CRYSTALS
!               --------------------------------
!
IF (LIMAP%NMOM_I .GE. 2) THEN
   ZMASK(D%NIJB:D%NIJE,:) = 0.0
   ZW(D%NIJB:D%NIJE,:) = 0.
   WHERE (ZRIS(D%NIJB:D%NIJE,:) <= ZRTMIN(4) .OR. ZCIS(D%NIJB:D%NIJE,:) <= ZCTMIN(4)) 
      ZRVS(D%NIJB:D%NIJE,:) = ZRVS(D%NIJB:D%NIJE,:) + ZRIS(D%NIJB:D%NIJE,:) 
      PTHS(D%NIJB:D%NIJE,:) = PTHS(D%NIJB:D%NIJE,:) - ZRIS(D%NIJB:D%NIJE,:)*ZLS(D%NIJB:D%NIJE,:) &
        & /(ZCPH(D%NIJB:D%NIJE,:)*ZEXNS(D%NIJB:D%NIJE,:))
      ZRIS(D%NIJB:D%NIJE,:) = 0.0
      ZW(D%NIJB:D%NIJE,:)   = MAX(ZCIS(D%NIJB:D%NIJE,:),0.)
      ZCIS(D%NIJB:D%NIJE,:) = 0.0
   END WHERE
   !
   ZZW1(D%NIJB:D%NIJE,:) = 0.
   IF (LIMAP%NMOD_IFN .GE. 1) ZZW1(D%NIJB:D%NIJE,:) = ZZW1(D%NIJB:D%NIJE,:) + SUM(ZINS,DIM=3)
   IF (LIMAP%NMOD_IMM .GE. 1) ZZW1(D%NIJB:D%NIJE,:) = ZZW1(D%NIJB:D%NIJE,:) + SUM(ZNIS,DIM=3)
   ZW (D%NIJB:D%NIJE,:) = MIN( ZW(D%NIJB:D%NIJE,:), ZZW1(D%NIJB:D%NIJE,:) )
   ZZW2(D%NIJB:D%NIJE,:) = 0.
   WHERE ( ZW(D%NIJB:D%NIJE,:) > 0. )
      ZMASK(D%NIJB:D%NIJE,:) = 1.0
      ZZW2(D%NIJB:D%NIJE,:) = ZW(D%NIJB:D%NIJE,:) / ZZW1(D%NIJB:D%NIJE,:)
   ENDWHERE
   !
   IF (LIMAP%NMOD_IFN.GE.1) THEN
      DO IMOD = 1, LIMAP%NMOD_IFN
         ZIFS(D%NIJB:D%NIJE,:,IMOD) = ZIFS(D%NIJB:D%NIJE,:,IMOD) +                    &
              ZMASK(D%NIJB:D%NIJE,:) * ZINS(D%NIJB:D%NIJE,:,IMOD) * ZZW2(D%NIJB:D%NIJE,:)
         ZINS(D%NIJB:D%NIJE,:,IMOD) = ZINS(D%NIJB:D%NIJE,:,IMOD) -                    &
              ZMASK(D%NIJB:D%NIJE,:) * ZINS(D%NIJB:D%NIJE,:,IMOD) * ZZW2(D%NIJB:D%NIJE,:)
         ZINS(D%NIJB:D%NIJE,:,IMOD) = MAX( 0.0 , ZINS(D%NIJB:D%NIJE,:,IMOD) )
      ENDDO
   END IF
   !
   IF (LIMAP%NMOD_IMM.GE.1) THEN
      IMOD_IMM = 0
      DO IMOD = 1, LIMAP%NMOD_CCN
         IF (LIMAP%NIMM(IMOD) == 1) THEN 
            IMOD_IMM = IMOD_IMM + 1 
            ZNAS(D%NIJB:D%NIJE,:,IMOD)     = ZNAS(D%NIJB:D%NIJE,:,IMOD) +                     &
                 ZMASK(D%NIJB:D%NIJE,:) * ZNIS(D%NIJB:D%NIJE,:,IMOD_IMM) * ZZW2(D%NIJB:D%NIJE,:)
            ZNIS(D%NIJB:D%NIJE,:,IMOD_IMM) = ZNIS(D%NIJB:D%NIJE,:,IMOD_IMM) -                 &
                 ZMASK(D%NIJB:D%NIJE,:) * ZNIS(D%NIJB:D%NIJE,:,IMOD_IMM) * ZZW2(D%NIJB:D%NIJE,:)
            ZNIS(D%NIJB:D%NIJE,:,IMOD_IMM) = MAX( 0.0 , ZNIS(D%NIJB:D%NIJE,:,IMOD_IMM) )
         END IF
      ENDDO
   END IF
END IF
!
!-------------------------------------------------------------------------------
!
!*       6.     SAVE CHANGES & CLEANING
!               -----------------------
!
! 3D water mixing ratios
PRS(D%NIJB:D%NIJE,:,1) = ZRVS(D%NIJB:D%NIJE,:)
IF ( KRR .GE. 2 ) PRS(D%NIJB:D%NIJE,:,2) = ZRCS(D%NIJB:D%NIJE,:)
IF ( KRR .GE. 3 ) PRS(D%NIJB:D%NIJE,:,3) = ZRRS(D%NIJB:D%NIJE,:)
IF ( KRR .GE. 4 ) PRS(D%NIJB:D%NIJE,:,4) = ZRIS(D%NIJB:D%NIJE,:)
IF ( KRR .GE. 5 ) PRS(D%NIJB:D%NIJE,:,5) = ZRSS(D%NIJB:D%NIJE,:)
IF ( KRR .GE. 6 ) PRS(D%NIJB:D%NIJE,:,6) = ZRGS(D%NIJB:D%NIJE,:)
IF ( KRR .GE. 7 ) PRS(D%NIJB:D%NIJE,:,7) = ZRHS(D%NIJB:D%NIJE,:)
!
! Prepare 3D number concentrations
!
IF ( LIMAP%NMOM_C.GE.2 ) PSVS(D%NIJB:D%NIJE,:,ISV_LIMA_NC) = ZCCS(D%NIJB:D%NIJE,:)
IF ( LIMAP%LSCAV .AND. LIMAP%LAERO_MASS ) PSVS(D%NIJB:D%NIJE,:,ISV_LIMA_SCAVMASS) = ZMAS(D%NIJB:D%NIJE,:)
IF ( LIMAP%NMOM_C.GE.1 .AND. LIMAP%NMOD_CCN.GE.1 ) THEN
   PSVS(D%NIJB:D%NIJE,:,ISV_LIMA_CCN_FREE:ISV_LIMA_CCN_FREE+LIMAP%NMOD_CCN-1) = ZNFS(D%NIJB:D%NIJE,:,:)
   PSVS(D%NIJB:D%NIJE,:,ISV_LIMA_CCN_ACTI:ISV_LIMA_CCN_ACTI+LIMAP%NMOD_CCN-1) = ZNAS(D%NIJB:D%NIJE,:,:)
END IF
IF ( LIMAP%NMOM_I.GE.1 .AND. LIMAP%NMOD_IFN.GE.1 ) THEN
   PSVS(D%NIJB:D%NIJE,:,ISV_LIMA_IFN_FREE:ISV_LIMA_IFN_FREE+LIMAP%NMOD_IFN-1) = ZIFS(D%NIJB:D%NIJE,:,:)
   PSVS(D%NIJB:D%NIJE,:,ISV_LIMA_IFN_NUCL:ISV_LIMA_IFN_NUCL+LIMAP%NMOD_IFN-1) = ZINS(D%NIJB:D%NIJE,:,:)
END IF
IF ( LIMAP%NMOM_I.GE.1 .AND. LIMAP%NMOD_IMM.GE.1 ) THEN
   PSVS(D%NIJB:D%NIJE,:,ISV_LIMA_IMM_NUCL:ISV_LIMA_IMM_NUCL+LIMAP%NMOD_IMM-1) = ZNIS(D%NIJB:D%NIJE,:,:)
END IF
!
! Initialize budgets
!
IF ( BUCONF%LBU_ENABLE ) THEN
  IF ( BUCONF%LBUDGET_TH ) ZWKBUD(:,:) = PTHS(:,:) * PRHODJ(:,:)
  IF ( BUCONF%LBUDGET_TH ) CALL TBUDGETS(NBUDGET_TH)%PTR%END_PHY(D, 'CEDS', ZWKBUD )
  IF ( BUCONF%LBUDGET_RV ) ZWKBUD(:,:) = ZRVS(:,:) * PRHODJ(:,:)
  IF ( BUCONF%LBUDGET_RV ) CALL TBUDGETS(NBUDGET_RV)%PTR%END_PHY(D, 'CEDS', ZWKBUD )
  IF ( BUCONF%LBUDGET_RC ) ZWKBUD(:,:) = ZRCS(:,:) * PRHODJ(:,:)
  IF ( BUCONF%LBUDGET_RC ) CALL TBUDGETS(NBUDGET_RC)%PTR%END_PHY(D, 'CEDS', ZWKBUD )
  IF ( BUCONF%LBUDGET_RI ) ZWKBUD(:,:) = ZRIS(:,:) * PRHODJ(:,:)
  IF ( BUCONF%LBUDGET_RI ) CALL TBUDGETS(NBUDGET_RI)%PTR%END_PHY(D, 'CEDS', ZWKBUD )
  IF ( BUCONF%LBUDGET_SV ) THEN
    IF ( LIMAP%NMOM_C.GE.2) ZWKBUD(:,:) = ZCCS(:,:) * PRHODJ(:,:)
    IF ( LIMAP%NMOM_C.GE.2) &
      CALL TBUDGETS(NBUDGET_SV1 - 1 + TNSV%NSV_LIMA_NC)%PTR%END_PHY(D, 'CEDS', ZWKBUD )
    IF ( LIMAP%LSCAV .AND. LIMAP%LAERO_MASS ) ZWKBUD(:,:) = ZMAS(:,:) * PRHODJ(:,:)
    IF ( LIMAP%LSCAV .AND. LIMAP%LAERO_MASS ) &
      CALL TBUDGETS(NBUDGET_SV1 - 1 + TNSV%NSV_LIMA_SCAVMASS)%PTR%END_PHY(D, 'CEDS', ZWKBUD )
    IF ( LIMAP%NMOM_C.GE.1 ) THEN
      DO IL = 1, LIMAP%NMOD_CCN
        IDX = NBUDGET_SV1 - 1 + TNSV%NSV_LIMA_CCN_FREE - 1 + IL
        ZWKBUD(:,:) = ZNFS(:,:, IL) * PRHODJ(:,:)
        CALL TBUDGETS(IDX)%PTR%END_PHY(D, 'CEDS', ZWKBUD )
        IDX = NBUDGET_SV1 - 1 + TNSV%NSV_LIMA_CCN_ACTI - 1 + IL
        ZWKBUD(:,:) = ZNAS(:,:, IL) * PRHODJ(:,:)
        CALL TBUDGETS(IDX)%PTR%END_PHY(D, 'CEDS', ZWKBUD )
      END DO
    END IF
  END IF
END IF
!
DEALLOCATE(ZRTMIN)
DEALLOCATE(ZCTMIN)
IF (ALLOCATED(ZNFS)) DEALLOCATE(ZNFS)
IF (ALLOCATED(ZNAS)) DEALLOCATE(ZNAS)
IF (ALLOCATED(ZNFT)) DEALLOCATE(ZNFT)
IF (ALLOCATED(ZNAT)) DEALLOCATE(ZNAT)
IF (ALLOCATED(ZIFS)) DEALLOCATE(ZIFS)
IF (ALLOCATED(ZINS)) DEALLOCATE(ZINS)
IF (ALLOCATED(ZNIS)) DEALLOCATE(ZNIS)
!
!------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('LIMA_ADJUST_SPLIT', 1, ZHOOK_HANDLE)
!
CONTAINS
!
INCLUDE "criauti.func.h"
!
END SUBROUTINE LIMA_ADJUST_SPLIT
