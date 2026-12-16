MODULE MODI_SHALLOW_MF
INTERFACE
SUBROUTINE SHALLOW_MF(D, CST, NEBN, PARAMMF, TURBN, CSTURB, ICEP, KRR, KRRL,&
 KRRI, KSV, ONOMIXLG,KSV_LGBEG,KSV_LGEND, PTSTEP, PDZZ, PZZ, PRHODJ, PRHODREF,&
 PPABSM, PEXNM, PSFTH,PSFRV, PTHM,PRM,PUM,PVM,PTKEM,PSVM, PDUDT_MF,PDVDT_MF&
,PDTKEDT_MF, PDTHLDT_MF,PDRTDT_MF,PDSVDT_MF, PSIGMF,PRC_MF,PRI_MF,PCF_MF,&
 PHLC_HRC, PHLC_HCF, PHLI_HRI, PHLI_HCF, PWEIGHT_MF_CLOUD, PFLXZTHVMF,&
 PFLXZTHMF,PFLXZRMF,PFLXZUMF,PFLXZVMF,PFLXZTKEMF, PTHL_UP,PRT_UP,PRV_UP,PRC_UP&
,PRI_UP, PU_UP, PV_UP, PTKE_UP, PTHV_UP, PW_UP, PFRAC_UP,PEMF,PDETR,PENTR&
,PTAUFUNC, KKLCL,KKETL,KKCTL,PDX,PDY,PRSVS,PSVMIN, PXCTV,PXCMF,BUCONF, TBUDGETS&
, KBUDGETS )

!$ACDC singlecolumn --nocreate-interface

USE MODD_BUDGET, ONLY: TBUDGETCONF_T, TBUDGETDATA_PTR
USE MODD_DIMPHYEX, ONLY: DIMPHYEX_T
USE MODD_CST, ONLY: CST_T
USE MODD_NEB_N, ONLY: NEB_T
USE MODD_PARAM_MFSHALL_N, ONLY: PARAM_MFSHALL_T
USE MODD_TURB_N, ONLY: TURB_T
USE MODD_CTURB, ONLY: CSTURB_T
USE MODD_RAIN_ICE_PARAM_N, ONLY: RAIN_ICE_PARAM_T
USE MODD_PARAMETERS, ONLY: JPSVMAX
IMPLICIT NONE

TYPE(DIMPHYEX_T), INTENT(IN) :: D
TYPE(CST_T), INTENT(IN) :: CST
TYPE(NEB_T), INTENT(IN) :: NEBN
TYPE(PARAM_MFSHALL_T), INTENT(IN) :: PARAMMF
TYPE(TURB_T), INTENT(IN) :: TURBN
TYPE(CSTURB_T), INTENT(IN) :: CSTURB
TYPE(RAIN_ICE_PARAM_T), INTENT(IN) :: ICEP
INTEGER, INTENT(IN) :: KRR
INTEGER, INTENT(IN) :: KRRL
INTEGER, INTENT(IN) :: KRRI
INTEGER, INTENT(IN) :: KSV
LOGICAL, INTENT(IN) :: ONOMIXLG
INTEGER, INTENT(IN) :: KSV_LGBEG
INTEGER, INTENT(IN) :: KSV_LGEND
REAL, INTENT(IN) :: PTSTEP
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PZZ
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PDZZ
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PRHODJ
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PRHODREF
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PPABSM
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PEXNM

REAL, DIMENSION(D%NIJT), INTENT(IN) :: PSFTH,PSFRV
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PTHM
REAL, DIMENSION(D%NIJT,D%NKT,KRR), INTENT(IN) :: PRM
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PUM,PVM
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PTKEM
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PTAUFUNC
REAL, DIMENSION(D%NIJT,D%NKT,KSV), INTENT(IN) :: PSVM

REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT):: PDUDT_MF
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT):: PDVDT_MF
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT):: PDTKEDT_MF
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT):: PDTHLDT_MF
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT):: PDRTDT_MF
REAL, DIMENSION(D%NIJT,D%NKT,KSV), INTENT(OUT):: PDSVDT_MF

REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT) :: PSIGMF,PRC_MF,PRI_MF,PCF_MF
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT) :: PHLC_HRC, PHLC_HCF, PHLI_HRI,&
 PHLI_HCF
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT) :: PWEIGHT_MF_CLOUD
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT) :: PFLXZTHVMF
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT) :: PFLXZTHMF
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT) :: PFLXZRMF
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT) :: PFLXZUMF
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT) :: PFLXZVMF
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT) :: PFLXZTKEMF
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) :: PTHL_UP
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) :: PRT_UP
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) :: PRV_UP
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) :: PU_UP
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) :: PV_UP
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) :: PTKE_UP
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) :: PRC_UP
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) :: PRI_UP
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) :: PTHV_UP
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) :: PW_UP
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) :: PFRAC_UP
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) :: PEMF
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT) :: PDETR
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT) :: PENTR
INTEGER,DIMENSION(D%NIJT), INTENT(OUT) :: KKLCL,KKETL,KKCTL
REAL, INTENT(IN) :: PDX, PDY
REAL, DIMENSION(D%NIJT,D%NKT,KSV), INTENT(IN), OPTIONAL :: PRSVS
REAL,DIMENSION(JPSVMAX), INTENT(IN), OPTIONAL :: PSVMIN
REAL,DIMENSION(D%NIJT), INTENT(IN), OPTIONAL :: PXCTV
REAL,DIMENSION(D%NIJT), INTENT(IN), OPTIONAL :: PXCMF
TYPE(TBUDGETCONF_T), INTENT(IN), OPTIONAL :: BUCONF
TYPE(TBUDGETDATA_PTR), DIMENSION(KBUDGETS), INTENT(INOUT), OPTIONAL :: TBUDGETS
INTEGER, INTENT(IN) :: KBUDGETS




END SUBROUTINE SHALLOW_MF
END INTERFACE
END MODULE MODI_SHALLOW_MF
!MNH_LIC Copyright 1994-2023 CNRS, Meteo-France and Universite Paul Sabatier
!MNH_LIC This is part of the Meso-NH software governed by the CeCILL-C licence
!MNH_LIC version 1. See LICENSE, CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt
!MNH_LIC for details. version 1.
!-----------------------------------------------------------------
!     #################################################################
      SUBROUTINE SHALLOW_MF(D, CST, NEBN, PARAMMF, TURBN, CSTURB, ICEP, &
                KRR, KRRL, KRRI, KSV,                                 &
                ONOMIXLG,KSV_LGBEG,KSV_LGEND,                         &
                PTSTEP,                                               &
                PDZZ, PZZ,                                            &
                PRHODJ, PRHODREF,                                     &
                PPABSM, PEXNM,                                        &
                PSFTH,PSFRV,                                          &
                PTHM,PRM,PUM,PVM,PTKEM,PSVM,                          &
                PDUDT_MF,PDVDT_MF,PDTKEDT_MF,                         &
                PDTHLDT_MF,PDRTDT_MF,PDSVDT_MF,                       &
                PSIGMF,PRC_MF,PRI_MF,PCF_MF,                          &
                PHLC_HRC, PHLC_HCF, PHLI_HRI, PHLI_HCF,               &
                PWEIGHT_MF_CLOUD, PFLXZTHVMF,                         &
                PFLXZTHMF,PFLXZRMF,PFLXZUMF,PFLXZVMF,PFLXZTKEMF,      &
                PTHL_UP,PRT_UP,PRV_UP,PRC_UP,PRI_UP,                  &
                PU_UP, PV_UP, PTKE_UP, PTHV_UP, PW_UP,                &
                PFRAC_UP,PEMF,PDETR,PENTR,PTAUFUNC,                   &
                KKLCL,KKETL,KKCTL,PDX,PDY,PRSVS,PSVMIN,               &
                PXCTV,PXCMF,BUCONF, TBUDGETS, KBUDGETS                )

!$ACDC singlecolumn --nocreate-interface

!     #################################################################
!!
!!****  *SHALLOW_MF* -
!!
!!
!!    PURPOSE
!!    -------
!!****  The purpose of this routine is
!!
!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!     REFERENCE
!!     ---------
!!
!!
!!     AUTHOR
!!     ------
!!     J.Pergaud
!!
!!    MODIFICATIONS
!!    -------------
!!      Original
!!      V.Masson 09/2010 : optimization
!!      S. Riette 18 May 2010 interface changed due to ice correction
!!      S.Riette DUAL case
!!      S. Riette Jan 2012: support for both order of vertical levels
!!      R.Honnert 07/2012 : elemnts of Rio according to Bouteloup
!!      R.Honnert 07/2012 : MF gray zone
!!      R.Honnert 10/2016 : SURF=gray zone initilisation + EDKF
!!      R.Honnert 10/2016 : Update with Arome
!!      S. Riette Nov 2016: HFRAC_ICE support
!!      Philippe Wautelet 28/05/2018: corrected truncated integer division (2/3 -> 2./3.)
!!      Q.Rodier  01/2019 : support RM17 mixing length
!!      R.Honnert 1/2019  : remove SURF
!  P. Wautelet 10/04/2019: replace ABORT and STOP calls by Print_msg
!  R. Honnert     04/2021: remove HRIO and BOUT schemes
!!      A. Marcel Jan 2025: TKE mixing
!!      A. Marcel Jan 2025: bi-Gaussian PDF and associated subgrid precipitation
!!      A. Marcel Jan 2025: KIC formulation from Rooy and Siebesma (2008)
!!      A. Marcel Jan 2025: relaxation of the small fraction assumption
!! --------------------------------------------------------------------------
!
!*      0. DECLARATIONS
!          ------------
!
USE MODE_SHUMAN_PHY, ONLY: MXM_PHY, MYM_PHY
USE YOMHOOK,    ONLY: LHOOK, DR_HOOK, JPHOOK
!
USE MODD_BUDGET,          ONLY: TBUDGETCONF_t, TBUDGETDATA_PTR, NBUDGET_U,  NBUDGET_V, &
                                NBUDGET_TH,  NBUDGET_RV, NBUDGET_SV1
USE MODD_DIMPHYEX,        ONLY: DIMPHYEX_t
USE MODD_CST,             ONLY: CST_t
USE MODD_NEB_n,           ONLY: NEB_t
USE MODD_PARAM_MFSHALL_n, ONLY: PARAM_MFSHALL_t
USE MODD_TURB_n,          ONLY: TURB_t
USE MODD_CTURB,           ONLY: CSTURB_t
USE MODD_RAIN_ICE_PARAM_n, ONLY: RAIN_ICE_PARAM_t
USE MODD_PARAMETERS,      ONLY: JPSVMAX
!
USE MODE_COMPUTE_MF_CLOUD,       ONLY: COMPUTE_MF_CLOUD
USE MODE_COMPUTE_UPDRAFT,        ONLY: COMPUTE_UPDRAFT
USE MODE_COMPUTE_UPDRAFT_RAHA,   ONLY: COMPUTE_UPDRAFT_RAHA
USE MODE_COMPUTE_UPDRAFT_RHCJ10, ONLY: COMPUTE_UPDRAFT_RHCJ10
USE MODE_MF_TURB,                ONLY: MF_TURB
USE MODE_MF_TURB_EXPL,           ONLY: MF_TURB_EXPL
USE MODE_MSG,                    ONLY: PRINT_MSG
USE MODE_THL_RT_FROM_TH_R_MF,    ONLY: THL_RT_FROM_TH_R_MF
USE MODD_IO, ONLY:NVERB_FATAL
!
IMPLICIT NONE

!*                    0.1  Declaration of Arguments
!
!
!
TYPE(DIMPHYEX_t),       INTENT(IN)   :: D            ! PHYEX variables dimensions structure
TYPE(CST_t),            INTENT(IN)   :: CST          ! modd_cst general constant structure
TYPE(NEB_t),            INTENT(IN)   :: NEBN
TYPE(PARAM_MFSHALL_t),  INTENT(IN)   :: PARAMMF
TYPE(TURB_t),           INTENT(IN)   :: TURBN        ! modn_turbn (turb namelist) structure
TYPE(CSTURB_t),         INTENT(IN)   :: CSTURB       ! modd_csturb turb constant structure
TYPE(RAIN_ICE_PARAM_t), INTENT(IN)   :: ICEP
INTEGER,                INTENT(IN)   :: KRR          ! number of moist var.
INTEGER,                INTENT(IN)   :: KRRL         ! number of liquid water var.
INTEGER,                INTENT(IN)   :: KRRI         ! number of ice water var.
INTEGER,                INTENT(IN)   :: KSV          ! number of scalar var.
LOGICAL,                INTENT(IN)   :: ONOMIXLG  ! False if mixing of lagrangian tracer
INTEGER,                INTENT(IN)   :: KSV_LGBEG ! first index of lag. tracer
INTEGER,                INTENT(IN)   :: KSV_LGEND ! last  index of lag. tracer
REAL,                   INTENT(IN)   :: PTSTEP    ! Dynamical timestep
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN) ::  PZZ         ! Height of flux point
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN) ::  PDZZ        ! Metric coefficients
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN) ::  PRHODJ      ! dry density * Grid size
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN) ::  PRHODREF    ! dry density of the reference state
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN) ::  PPABSM      ! Pressure at time t-1
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN) ::  PEXNM       ! Exner function at t-dt

REAL, DIMENSION(D%NIJT),         INTENT(IN) ::  PSFTH,PSFRV ! normal surface fluxes of theta and Rv
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN) ::  PTHM        ! Theta at t-dt
REAL, DIMENSION(D%NIJT,D%NKT,KRR), INTENT(IN) ::  PRM         ! water var. at t-dt
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN) ::  PUM,PVM     ! wind components at t-dt
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN) ::  PTKEM       ! tke at t-dt
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN) ::  PTAUFUNC    ! profile convection time scale
REAL, DIMENSION(D%NIJT,D%NKT,KSV), INTENT(IN) ::  PSVM        ! scalar variable a t-dt

REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(OUT)::  PDUDT_MF     ! tendency of U   by massflux scheme
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(OUT)::  PDVDT_MF     ! tendency of V   by massflux scheme
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(OUT)::  PDTKEDT_MF   ! tendency of TKE by massflux scheme
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(OUT)::  PDTHLDT_MF   ! tendency of thl by massflux scheme
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(OUT)::  PDRTDT_MF    ! tendency of rt  by massflux scheme
REAL, DIMENSION(D%NIJT,D%NKT,KSV), INTENT(OUT)::  PDSVDT_MF    ! tendency of Sv  by massflux scheme

REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT)     ::  PSIGMF,PRC_MF,PRI_MF,PCF_MF ! cloud info for the cloud scheme
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT)     ::  PHLC_HRC, PHLC_HCF, PHLI_HRI, PHLI_HCF ! low/high cloud diagnostics
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT)     ::  PWEIGHT_MF_CLOUD ! weight coefficient for the mass-flux cloud
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT)     ::  PFLXZTHVMF           ! Thermal production for TKE scheme
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT)     ::  PFLXZTHMF
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT)     ::  PFLXZRMF
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT)     ::  PFLXZUMF
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT)     ::  PFLXZVMF
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT)     ::  PFLXZTKEMF
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) ::  PTHL_UP   ! Thl updraft characteristics
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) ::  PRT_UP    ! Rt  updraft characteristics
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) ::  PRV_UP    ! Vapor updraft characteristics
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) ::  PU_UP     ! U wind updraft characteristics
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) ::  PV_UP     ! V wind updraft characteristics
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) ::  PTKE_UP   ! TKE updraft characteristics
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) ::  PRC_UP    ! cloud content updraft characteristics
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) ::  PRI_UP    ! ice content   updraft characteristics
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) ::  PTHV_UP   ! Thv   updraft characteristics
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) ::  PW_UP     ! vertical speed updraft characteristics
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) ::  PFRAC_UP  ! updraft fraction
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) ::  PEMF      ! updraft mass flux
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT) ::  PDETR     ! updraft detrainment
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT) ::  PENTR     ! updraft entrainment
INTEGER,DIMENSION(D%NIJT),     INTENT(OUT) :: KKLCL,KKETL,KKCTL ! level of LCL,ETL and CTL
REAL,                          INTENT(IN)  :: PDX, PDY
REAL, DIMENSION(D%NIJT,D%NKT,KSV),      INTENT(IN),    OPTIONAL :: PRSVS ! sources of sv (for Budgets with lagrangian tracer)
REAL,DIMENSION(JPSVMAX),                INTENT(IN),    OPTIONAL :: PSVMIN       ! minimum value for SV variables (for Budgets)
REAL,DIMENSION(D%NIJT),                 INTENT(IN),    OPTIONAL :: PXCTV       ! SPP variable for turbulence
REAL,DIMENSION(D%NIJT),                 INTENT(IN),    OPTIONAL :: PXCMF       ! SPP variable for shallow convection
TYPE(TBUDGETCONF_t),                    INTENT(IN),    OPTIONAL :: BUCONF       ! budget structure
TYPE(TBUDGETDATA_PTR), DIMENSION(KBUDGETS), INTENT(INOUT), OPTIONAL :: TBUDGETS
INTEGER,                                INTENT(IN)              :: KBUDGETS     ! option. because not used in arpifs

!
!                     0.2  Declaration of local variables
!
REAL, DIMENSION(D%NIJT,D%NKT) ::     &
          ZTHLM,                                  & !
          ZRTM,                                   & !
          ZTHVM,                                  & !
          ZWORK,ZWORK2,                           &
          ZEMF_O_RHODREF,                         & ! entrainment/detrainment
          ZBUO_INTEG                                ! integrated buoyancy
REAL, DIMENSION(D%NIJT,D%NKT) :: ZFRAC_ICE
REAL, DIMENSION(D%NIJT,D%NKT) :: ZWK
REAL, DIMENSION(D%NIJT,D%NKT) :: ZINV_DZZ ! inverse of the vertical metric coefficient

REAL, DIMENSION(D%NIJT,D%NKT,KSV) ::  &
                                          ZSV_UP,&  ! updraft scalar var.
                                          ZFLXZSVMF ! Flux
REAL, DIMENSION(D%NIJT) :: ZDEPTH             ! Deepness of cloud
REAL, DIMENSION(D%NIJT) :: ZXCTV, ZXCMF       ! 2D (possibly perturbed) version of TURBN%XCTV and PARAMMF%XCMF
REAL, DIMENSION(D%NIJT,D%NKT) :: ZFRAC_ICE_UP ! liquid/solid fraction in updraft
REAL, DIMENSION(D%NIJT,D%NKT) :: ZRSAT_UP ! Rsat in updraft
REAL, DIMENSION(D%NIJT,D%NKT) :: ZTH_UP

LOGICAL :: GENTR_DETR  ! flag to recompute entrainment, detrainment and mass flux
INTEGER :: JIJ, JK, JSV
INTEGER :: IIJB,IIJE ! physical horizontal domain indices
INTEGER :: IKT
!
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE
CHARACTER(LEN=100) :: CTEMP
!------------------------------------------------------------------------

!!! 1. Initialisation
IF (LHOOK) CALL DR_HOOK('SHALLOW_MF',0,ZHOOK_HANDLE)
!
IIJE=D%NIJE
IIJB=D%NIJB
IKT=D%NKT
!
!$mnh_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
ZINV_DZZ(:,:) = 1. / PDZZ(:,:)
!$mnh_end_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
!
IF (PRESENT(PXCTV)) THEN
  ZXCTV(:) = PXCTV(:)
ELSE
  ZXCTV(:) = TURBN%XCTV
ENDIF
!
IF (PRESENT(PXCMF)) THEN
  ZXCMF(:) = PXCMF(:)
ELSE
  ZXCMF(:) = PARAMMF%XCMF
ENDIF
!
! updraft governing variables
IF (PARAMMF%CMF_UPDRAFT == 'EDKF'  .OR. PARAMMF%CMF_UPDRAFT == 'RHCJ') THEN
  PENTR(:,:)      = 1.E20
  PDETR(:,:)      = 1.E20
  PEMF(:,:)       = 1.E20
  ZBUO_INTEG(:,:) = 1.E20
ENDIF

! Thermodynamics functions
ZFRAC_ICE(:,:) = 0.
IF (KRR.GE.4) THEN
  !$mnh_expand_where(JIJ=IIJB:IIJE,JK=1:IKT)
  WHERE(PRM(:,:,2)+PRM(:,:,4) > 1.E-20)
    ZFRAC_ICE(:,:) = PRM(:,:,4) / (PRM(:,:,2)+PRM(:,:,4))
  ENDWHERE
  !$mnh_end_expand_where(JIJ=IIJB:IIJE,JK=1:IKT)
ENDIF
!$mnh_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
ZWK(:,:)=PTHM(:,:)*PEXNM(:,:)
!$mnh_end_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
CALL COMPUTE_FRAC_ICE(CST, NEBN%CFRAC_ICE_SHALLOW_MF,NEBN,ZFRAC_ICE(:,:),ZWK(:,:))

! Conservative variables at t-dt
CALL THL_RT_FROM_TH_R_MF(D, CST, KRR,KRRL,KRRI,    &
                         PTHM, PRM, PEXNM, &
                         ZTHLM, ZRTM       )

! Virtual potential temperature at t-dt
!$mnh_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
ZTHVM(:,:) = PTHM(:,:)*&
                             & ((1.+CST%XRV / CST%XRD *PRM(:,:,1))/(1.+ZRTM(:,:)))
!$mnh_end_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
!
!!! 2. Compute updraft
!!!    ---------------
!
IF (PARAMMF%CMF_UPDRAFT == 'EDKF') THEN
  GENTR_DETR = .TRUE.
  CALL COMPUTE_UPDRAFT(D, CST, NEBN, PARAMMF, TURBN, CSTURB,     &
                       KSV, GENTR_DETR,                          &
                       ONOMIXLG,KSV_LGBEG,KSV_LGEND,             &
                       PZZ,PDZZ,ZINV_DZZ,                        &
                       PSFTH,PSFRV,PEXNM, PPABSM,PRHODREF,       &
                       PUM,PVM,PTKEM,                            &
                       PTHM,PRM(:,:,1),ZTHLM,ZRTM,PSVM,          &
                       ZTH_UP,PTHL_UP,PRT_UP,PRV_UP,PRC_UP,PRI_UP, &
                       PTHV_UP, PW_UP, PU_UP, PV_UP, ZSV_UP,     &
                       PFRAC_UP,ZFRAC_ICE_UP,ZRSAT_UP,PTKE_UP,PEMF,PDETR,&
                       PENTR,ZBUO_INTEG,KKLCL,KKETL,KKCTL,ZDEPTH,&
                       PDX,PDY,ZXCMF)
ELSEIF (PARAMMF%CMF_UPDRAFT == 'RHCJ') THEN
  GENTR_DETR = .TRUE.
  CALL COMPUTE_UPDRAFT_RHCJ10(D, CST, NEBN, PARAMMF, TURBN, CSTURB,&
                       KSV, GENTR_DETR,                          &
                       ONOMIXLG,KSV_LGBEG,KSV_LGEND,             &
                       PZZ,PDZZ,ZINV_DZZ,                        &
                       PSFTH,PSFRV,PPABSM,PRHODREF,              &
                       PUM,PVM,PTKEM,                            &
                       PTHM,PRM(:,:,1),ZTHLM,ZRTM,PSVM,          &
                       ZTH_UP,PTHL_UP,PRT_UP,PRV_UP,PRC_UP,PRI_UP,&
                       PTHV_UP, PW_UP, PU_UP, PV_UP, ZSV_UP,     &
                       PFRAC_UP,ZFRAC_ICE_UP,ZRSAT_UP,PTKE_UP,PEMF,PDETR,&
                       PENTR,ZBUO_INTEG,KKLCL,KKETL,KKCTL,ZDEPTH,&
                       ZXCMF )
ELSEIF (PARAMMF%CMF_UPDRAFT == 'RAHA') THEN
   CALL COMPUTE_UPDRAFT_RAHA(D, CST, NEBN, PARAMMF,              &
                       KSV, GENTR_DETR,                          &
                       ONOMIXLG,KSV_LGBEG,KSV_LGEND,             &
                       PZZ,ZINV_DZZ,                             &
                       PSFTH,PSFRV,                              &
                       PPABSM,PRHODREF,PUM,PVM,PTKEM,            &
                       PEXNM,PTHM,PRM(:,:,1),ZTHLM,ZRTM,         &
                       PSVM,ZTH_UP,PTHL_UP,PRT_UP,               &
                       PRV_UP,PRC_UP,PRI_UP, PTHV_UP,            &
                       PW_UP, PU_UP, PV_UP, ZSV_UP,              &
                       PFRAC_UP,ZFRAC_ICE_UP,ZRSAT_UP,PTKE_UP,    &
                       PEMF,PDETR,PENTR,                         &
                       ZBUO_INTEG,KKLCL,KKETL,KKCTL,             &
                       ZDEPTH )
ELSEIF (PARAMMF%CMF_UPDRAFT == 'DUAL') THEN
  !Updraft characteristics are already computed and received by interface
ELSE
  CTEMP='no updraft model for EDKF: CMF_UPDRAFT='//PARAMMF%CMF_UPDRAFT
  CALL PRINT_MSG( NVERB_FATAL, 'GEN', 'SHALLOW_MF', CTEMP)
ENDIF

!!! 5. Compute diagnostic convective cloud fraction and content
!!!    --------------------------------------------------------
!
CALL COMPUTE_MF_CLOUD(D,CST,TURBN,PARAMMF,ICEP,NEBN%LSTATNW, &
                      NEBN%LTAUCONV,KRR,KRRL,KRRI,      &
                      ZFRAC_ICE,                        &
                      PRV_UP,PRC_UP,PRI_UP,PEMF,        &
                      PTHL_UP,PRT_UP,PFRAC_UP,ZTH_UP,   &
                      PEXNM,ZTHLM,ZRTM,                 &
                      PTHM, PRM,                        &
                      ZINV_DZZ,KKLCL,                   &
                      PPABSM,PRHODREF,                  &
                      PRC_MF,PRI_MF,PCF_MF,PSIGMF,PTAUFUNC,&
                      PHLC_HRC, PHLC_HCF, PHLI_HRI, PHLI_HCF,&
                      PWEIGHT_MF_CLOUD,ZXCTV)

!!! 3. Compute fluxes of conservative variables and their divergence = tendency
!!!    ------------------------------------------------------------------------
!
!$mnh_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
ZEMF_O_RHODREF(:,:)=PEMF(:,:)/PRHODREF(:,:)
!$mnh_end_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)

IF ( PARAMMF%XIMPL_MF > 1.E-10 ) THEN
  CALL MF_TURB(D, KSV, PARAMMF, &
             ONOMIXLG,KSV_LGBEG,KSV_LGEND,                            &
             PTSTEP, ZINV_DZZ, PRHODJ, &
             ZTHLM,ZTHVM,ZRTM,PUM,PVM,PSVM,PTKEM,                     &
             PDTHLDT_MF,PDRTDT_MF,PDUDT_MF,PDVDT_MF,PDSVDT_MF,PDTKEDT_MF, &
             ZEMF_O_RHODREF,PTHL_UP,PTHV_UP,PRT_UP,PU_UP,PV_UP,ZSV_UP,PTKE_UP,&
             PFLXZTHMF,PFLXZTHVMF,PFLXZRMF,PFLXZUMF,PFLXZVMF,         &
             ZFLXZSVMF,PFLXZTKEMF,PFRAC_UP                            )
ELSE
  CALL MF_TURB_EXPL(D, PARAMMF,                                        &
         PRHODJ,ZTHLM,ZTHVM,ZRTM,PUM,PVM,PTKEM,                        &
         PDTHLDT_MF,PDRTDT_MF,PDUDT_MF,PDVDT_MF,PDTKEDT_MF,            &
         ZEMF_O_RHODREF,PTHL_UP,PTHV_UP,PRT_UP,PU_UP,PV_UP,PTKE_UP,    &
         PFLXZTHMF,PFLXZTHVMF,PFLXZRMF,PFLXZUMF,PFLXZVMF,PFLXZTKEMF,   &
         PFRAC_UP)
ENDIF

! security in the case PARAMMF%CMF_UPDRAFT = 'DUAL'
! to be modified if 'DUAL' is evolving (momentum mixing for example)
IF( PARAMMF%CMF_UPDRAFT == 'DUAL') THEN
  ! Now thetav_up from vdfhghtnn is used!
  PFLXZTHVMF(:,:)=0.
  ! Yes/No UV mixing!
  ! Now 50% momentum mixing if UVMIX TRUE (we know 100% too much 0% too little)
  ! If LMIXUV=FALSE have no impact (0.5*0.=0.)
  PDUDT_MF=0.5*PDUDT_MF
  PDVDT_MF=0.5*PDVDT_MF
ENDIF
!
IF(PRESENT(BUCONF)) THEN
 IF( BUCONF%LBUDGET_U ) THEN
   !$mnh_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
   ZWORK(:,:)=PRHODJ(:,:)*PDUDT_MF(:,:)
   !$mnh_end_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
   CALL MXM_PHY(D, ZWORK, ZWORK2)
   CALL TBUDGETS(NBUDGET_U)%PTR%ADD_PHY(D, 'MAFL', ZWORK2)
 END IF
!
 IF( BUCONF%LBUDGET_V ) THEN
   !$mnh_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
   ZWORK(:,:)=PRHODJ(:,:)*PDVDT_MF(:,:)
   !$mnh_end_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
   CALL MYM_PHY(D, ZWORK, ZWORK2)
   CALL TBUDGETS(NBUDGET_V)%PTR%ADD_PHY(D, 'MAFL', ZWORK2)
 END IF
!
 IF( BUCONF%LBUDGET_TH ) THEN
   !$mnh_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
   ZWORK(:,:)=PRHODJ(:,:)*PDTHLDT_MF(:,:)
   !$mnh_end_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
   CALL TBUDGETS(NBUDGET_TH)%PTR%ADD_PHY(D, 'MAFL', ZWORK)
 END IF
!
 IF( BUCONF%LBUDGET_RV ) THEN
   !$mnh_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
   ZWORK(:,:)=PRHODJ(:,:)*PDRTDT_MF(:,:)
   !$mnh_end_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
   CALL TBUDGETS(NBUDGET_RV)%PTR%ADD_PHY(D, 'MAFL', ZWORK)
 END IF
!
 IF( BUCONF%LBUDGET_SV ) THEN
   DO JSV=1,KSV
    IF (ONOMIXLG .AND. JSV >= KSV_LGBEG .AND. JSV<= KSV_LGEND) THEN
      !$mnh_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
      ZWORK(:,:)=MAX(PRSVS(:,:,JSV) + PRHODJ(:,:)* &
                             PDSVDT_MF(:,:,JSV),PSVMIN(JSV))
      ZWORK(:,:)=PRSVS(:,:,JSV) - ZWORK(:,:)
      !$mnh_end_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
    ELSE
      !$mnh_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
      ZWORK(:,:)=PRHODJ(:,:)*PDSVDT_MF(:,:,JSV)
      !$mnh_end_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
    END IF
    CALL TBUDGETS(NBUDGET_SV1 - 1 + JSV)%PTR%ADD_PHY(D, 'MAFL', ZWORK )
   END DO
 END IF
END IF
!
IF (LHOOK) CALL DR_HOOK('SHALLOW_MF',1,ZHOOK_HANDLE)
!
CONTAINS
INCLUDE "compute_frac_ice.func.h"
!
END SUBROUTINE SHALLOW_MF

