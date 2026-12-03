!MNH_LIC Copyright 1994-2014 CNRS, Meteo-France and Universite Paul Sabatier
!MNH_LIC This is part of the Meso-NH software governed by the CeCILL-C licence
!MNH_LIC version 1. See LICENSE, CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt  
!MNH_LIC for details. version 1.
!    ######################
     MODULE MODE_MF_TURB_EXPL
!    ######################
IMPLICIT NONE
CONTAINS
      SUBROUTINE MF_TURB_EXPL(D, PARAMMF, PTSTEP,                     &
                PRHODJ,PTHLM,PTHVM,PRTM,PUM,PVM,PTKEM,                &
                PTHLDT,PRTDT,PUDT,PVDT,PTKEDT,                        &
                PEMF,PTHL_UP,PTHV_UP,PRT_UP,PU_UP,PV_UP,PTKE_UP,      &
                PFLXZTHLMF,PFLXZTHVMF,PFLXZRMF,PFLXZUMF,PFLXZVMF,PFLXZTKEMF,&
                PFRAC_UP)

!$ACDC singlecolumn --dummy

!     #################################################################
!
!
!!****  *MF_TURB_EXPL* - computes the MF_turbulent source terms for the prognostic
!!                       variables (when PIMPL=0)
!!
!!    PURPOSE
!!    -------
!!****  The purpose of this routine is to compute the source terms in 
!!    the evolution equations due to the MF turbulent mixing. 
!!      The source term is computed as the divergence of the turbulent fluxes.
!
!!**  METHOD
!!    ------
!!    
!!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!     
!!
!!    MODIFICATIONS
!!    -------------
!!  A. Marcel Jan 2025: TKE mixing
!!      A. Marcel Jan 2025: relaxation of the small fraction assumption
!!      S. Riette Dec 2026: CMF_SUBSIDENCE, centred or upwind environmental value at the flux levels
!!      S. Riette Dec 2026: CMF_SUBSIDENCE='FCTP'/'FCTM', flux-corrected transport (new argument PTSTEP)
!!
!! --------------------------------------------------------------------------
!       
!*      0. DECLARATIONS
!          ------------
USE MODD_DIMPHYEX,        ONLY: DIMPHYEX_t
USE MODD_PARAM_MFSHALL_n, ONLY: PARAM_MFSHALL_t
!
USE YOMHOOK , ONLY : LHOOK, DR_HOOK, JPHOOK
USE MODE_SHUMAN_MF, ONLY: MZW_MF
USE MODE_MF_FCT, ONLY: MF_FCT_STEP

IMPLICIT NONE


!*      0.1  declarations of arguments


TYPE(DIMPHYEX_t),       INTENT(IN)   :: D
TYPE(PARAM_MFSHALL_t),  INTENT(IN)   :: PARAMMF
REAL,                   INTENT(IN)   :: PTSTEP ! time step (used by the FCT only)

REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN)   :: PRHODJ      ! dry density * Grid size

!   Conservative var. at t-dt
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) ::  PTHLM        ! conservative pot. temp.
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) ::  PRTM         ! water var.  where 

!  Virtual potential temperature at t-dt
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) ::  PTHVM 
!  Momentum at t-dt
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) ::  PUM
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) ::  PVM
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) ::  PTKEM ! TKE at t-dt
!
! Tendencies of conservative variables
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(OUT) ::  PTHLDT

REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(OUT) ::  PRTDT 

! Tendencies of momentum
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(OUT) ::  PUDT
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(OUT) ::  PVDT

REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(OUT) ::  PTKEDT ! Tendencies of TKE

! Updraft characteritics
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN)   ::  PEMF,PTHL_UP,PTHV_UP,PRT_UP,PU_UP,PV_UP,PTKE_UP
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN)   ::  PFRAC_UP

! Fluxes
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT)  ::  PFLXZTHLMF,PFLXZTHVMF,PFLXZRMF,PFLXZUMF,PFLXZVMF,PFLXZTKEMF

REAL, DIMENSION(D%NIJT,D%NKT) :: ZFLXZTHSMF,ZTHS_UP,ZTHSM  ! Theta S flux
REAL, DIMENSION(D%NIJT,D%NKT) :: ZQT_UP,ZQTM,ZTHSDT,ZQTDT
REAL, DIMENSION(D%NIJT,D%NKT) :: ZTHLM_F,ZRTM_F
REAL, DIMENSION(D%NIJT,D%NKT) :: ZRELAX_ALPHA_COEFF ! 1/(1-fraction)

INTEGER                              :: JK, JIJ            ! loop counter
INTEGER :: IIJB,IIJE ! physical horizontal domain indices
INTEGER :: IKT,IKB,IKE,IKL
REAL :: ZWUP ! weight of the mass level above the flux level for the environmental value at the flux level
LOGICAL :: GFCT ! .TRUE. for the flux-corrected transport
INTEGER :: IBOUND, IBOUND_UV ! kind of bounds used by the FCT (see MF_FCT)
REAL, DIMENSION(D%NIJT,D%NKT) :: ZEMF, ZONE ! mass flux (with the relaxation coefficient), 1.
REAL, DIMENSION(D%NIJT,D%NKT) :: ZVARL, ZTHSM_M, ZFLXCOR ! FCT work arrays
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!----------------------------------------------------------------------------
!
!*      1.PRELIMINARIES
!         -------------

IF (LHOOK) CALL DR_HOOK('MF_TURB_EXPL',0,ZHOOK_HANDLE)
!
IIJE=D%NIJE
IIJB=D%NIJB
IKT=D%NKT
IKB=D%NKB
IKE=D%NKE
IKL=D%NKL
!
PFLXZRMF(:,:)   = 0.
PFLXZTHVMF(:,:) = 0.
PFLXZTHLMF(:,:) = 0.
PFLXZUMF(:,:)   = 0.
PFLXZVMF(:,:)   = 0.
PFLXZTKEMF(:,:) = 0.
PTHLDT(:,:)     = 0.
PRTDT(:,:)      = 0.
PUDT(:,:)       = 0.
PVDT(:,:)       = 0.
PTKEDT(:,:)     = 0.
ZTHSDT(:,:)     = 0.
ZQTDT(:,:)      = 0.
!
! Environmental value at the flux levels for the compensating subsidence:
! centred (mean of the two adjacent mass levels) or upwind (mass level above,
! the environment subsiding), the latter being positive definite.
! With the flux-corrected transport (FCT), the upwind solution is corrected by the
! limited difference between the centred and upwind fluxes; the limitation ensures
! positivity ('FCTP', u and v not limited) or monotonicity ('FCTM')
GFCT=PARAMMF%CMF_SUBSIDENCE=='FCTP' .OR. PARAMMF%CMF_SUBSIDENCE=='FCTM'
IF(PARAMMF%CMF_SUBSIDENCE=='UPWD' .OR. GFCT) THEN
  ZWUP=1.
ELSE
  ZWUP=0.5
ENDIF
IF(PARAMMF%CMF_SUBSIDENCE=='FCTM') THEN
  IBOUND=2
  IBOUND_UV=2
ELSE
  IBOUND=1
  IBOUND_UV=0
ENDIF
!
IF(PARAMMF%LRELAX_ALPHA_MF) THEN
  !$mnh_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
  ZRELAX_ALPHA_COEFF(IIJB:IIJE, 1:IKT)=1./(1.-PFRAC_UP(IIJB:IIJE, 1:IKT))
  !$mnh_end_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
ELSE
  ZRELAX_ALPHA_COEFF(IIJB:IIJE, 1:IKT)=1.
ENDIF
!
!----------------------------------------------------------------------------
!
!*      2. COMPUTE THE MEAN FLUX OF CONSERVATIVE VARIABLES at time t-dt
!          (equation (3) of Soares et al)
!          + THE MEAN FLUX OF THETA_V (buoyancy flux)
!          -----------------------------------------------
!   ( Resulting fluxes are in flux level (w-point) as PEMF and PTHL_UP )

CALL MZW_MF(D, ZWUP, PRTM , ZRTM_F)
CALL MZW_MF(D, ZWUP, PTHLM, ZTHLM_F)
!$mnh_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
ZQTM(IIJB:IIJE,1:IKT)   = ZRTM_F(IIJB:IIJE,1:IKT)/(1.+ZRTM_F(IIJB:IIJE,1:IKT))
ZQT_UP(IIJB:IIJE,1:IKT) = PRT_UP(IIJB:IIJE,1:IKT)/(1.+PRT_UP(IIJB:IIJE,1:IKT))
ZTHS_UP(IIJB:IIJE,1:IKT)= PTHL_UP(IIJB:IIJE,1:IKT)*(1.+PARAMMF%XLAMBDA_MF*ZQT_UP(IIJB:IIJE,1:IKT))
ZTHSM(IIJB:IIJE,1:IKT)  = ZTHLM_F(IIJB:IIJE,1:IKT)*(1.+PARAMMF%XLAMBDA_MF*ZQTM(IIJB:IIJE,1:IKT))
!$mnh_end_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)

CALL MZW_MF(D, ZWUP, PTHLM, PFLXZTHLMF)
CALL MZW_MF(D, ZWUP, PRTM, PFLXZRMF)
CALL MZW_MF(D, ZWUP, PTHVM, PFLXZTHVMF)
!$mnh_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
PFLXZTHLMF(IIJB:IIJE,1:IKT)  = PEMF(IIJB:IIJE,1:IKT)*ZRELAX_ALPHA_COEFF(IIJB:IIJE,1:IKT)*&
                             & (PTHL_UP(IIJB:IIJE,1:IKT)-PFLXZTHLMF(IIJB:IIJE,1:IKT))  ! ThetaL
PFLXZRMF(IIJB:IIJE,1:IKT)    = PEMF(IIJB:IIJE,1:IKT)*ZRELAX_ALPHA_COEFF(IIJB:IIJE,1:IKT)*&
                             & (PRT_UP(IIJB:IIJE,1:IKT)-PFLXZRMF(IIJB:IIJE,1:IKT))  ! Rt
PFLXZTHVMF(IIJB:IIJE,1:IKT)  = PEMF(IIJB:IIJE,1:IKT)*ZRELAX_ALPHA_COEFF(IIJB:IIJE,1:IKT)*&
                             & (PTHV_UP(IIJB:IIJE,1:IKT)-PFLXZTHVMF(IIJB:IIJE,1:IKT))  ! ThetaV

ZFLXZTHSMF(IIJB:IIJE,1:IKT)  = PEMF(IIJB:IIJE,1:IKT)*ZRELAX_ALPHA_COEFF(IIJB:IIJE,1:IKT)*&
                             & (ZTHS_UP(IIJB:IIJE,1:IKT)-ZTHSM(IIJB:IIJE,1:IKT))    ! Theta S flux
!$mnh_end_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)

IF (PARAMMF%LMIXUV) THEN
  CALL MZW_MF(D, ZWUP, PUM, PFLXZUMF)
  CALL MZW_MF(D, ZWUP, PVM, PFLXZVMF)
  !$mnh_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
  PFLXZUMF(IIJB:IIJE,1:IKT)  = PEMF(IIJB:IIJE,1:IKT)*ZRELAX_ALPHA_COEFF(IIJB:IIJE,1:IKT)*&
                             & (PU_UP(IIJB:IIJE,1:IKT)-PFLXZUMF(IIJB:IIJE,1:IKT))  ! U
  PFLXZVMF(IIJB:IIJE,1:IKT)  = PEMF(IIJB:IIJE,1:IKT)*ZRELAX_ALPHA_COEFF(IIJB:IIJE,1:IKT)*&
                             & (PV_UP(IIJB:IIJE,1:IKT)-PFLXZVMF(IIJB:IIJE,1:IKT))  ! V
  !$mnh_end_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
ELSE
  PFLXZUMF(:,:) = 0.
  PFLXZVMF(:,:) = 0.
ENDIF

IF (PARAMMF%LMIXTKE) THEN
  CALL MZW_MF(D, ZWUP, PTKEM, PFLXZTKEMF)
  !$mnh_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
  PFLXZTKEMF(IIJB:IIJE,1:IKT) = PEMF(IIJB:IIJE,1:IKT)*ZRELAX_ALPHA_COEFF(IIJB:IIJE,1:IKT)*&
                              & (PTKE_UP(IIJB:IIJE,1:IKT)-PFLXZTKEMF(IIJB:IIJE,1:IKT))
  !$mnh_end_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
ELSE
  PFLXZTKEMF(:,:) = 0.
ENDIF
!----------------------------------------------------------------------------
!
!*      3. COMPUTE TENDENCIES OF CONSERVATIVE VARIABLES (or treated as such...)
!          (explicit formulation)
!          --------------------------------------------

DO JK=IKB,IKE-IKL,IKL
  DO JIJ=IIJB,IIJE
    PRTDT(JIJ,JK) = (PFLXZRMF(JIJ,JK) - PFLXZRMF(JIJ,JK+IKL)) / PRHODJ(JIJ,JK)
    ZQTDT(JIJ,JK) = PRTDT(JIJ,JK)/(1.+ ZRTM_F(JIJ,JK)*ZRTM_F(JIJ,JK))
    ZTHSDT(JIJ,JK)= (ZFLXZTHSMF(JIJ,JK) - ZFLXZTHSMF(JIJ,JK+IKL)) / PRHODJ(JIJ,JK)
    PTHLDT(JIJ,JK) = ZTHSDT(JIJ,JK)/(1.+PARAMMF%XLAMBDA_MF*ZQTM(JIJ,JK)) - ZTHLM_F(JIJ,JK)*PARAMMF%XLAMBDA_MF*ZQTDT(JIJ,JK)
  ENDDO
END DO

IF (PARAMMF%LMIXUV) THEN
  DO JK=IKB,IKE-IKL,IKL
    DO JIJ=IIJB,IIJE
      PUDT(JIJ,JK) = (PFLXZUMF(JIJ,JK) - PFLXZUMF(JIJ,JK+IKL)) / PRHODJ(JIJ,JK)
      PVDT(JIJ,JK) = (PFLXZVMF(JIJ,JK) - PFLXZVMF(JIJ,JK+IKL)) / PRHODJ(JIJ,JK)
    ENDDO
  END DO
ENDIF  

IF (PARAMMF%LMIXTKE) THEN
  DO JK=IKB,IKE-IKL,IKL
    DO JIJ=IIJB,IIJE
      PTKEDT(JIJ,JK) = (PFLXZTKEMF(JIJ,JK  ) - PFLXZTKEMF(JIJ,JK+IKL)) / PRHODJ(JIJ,JK)
    ENDDO
  END DO
ENDIF 

IF (GFCT) THEN
  !
  !*      4. FLUX-CORRECTED TRANSPORT
  !          ------------------------
  !       The upwind solutions (VAR+PTSTEP*tendency) are corrected by the limited
  !       antidiffusive fluxes (explicit, PIMPL=0)
  !
  !$mnh_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
  ZEMF(IIJB:IIJE,1:IKT)=PEMF(IIJB:IIJE,1:IKT)*ZRELAX_ALPHA_COEFF(IIJB:IIJE,1:IKT)
  ZONE(IIJB:IIJE,1:IKT)=1.
  ! Theta S at mass points, and its low-order solution
  ZTHSM_M(IIJB:IIJE,1:IKT)=PTHLM(IIJB:IIJE,1:IKT)*(1.+PARAMMF%XLAMBDA_MF*PRTM(IIJB:IIJE,1:IKT)/ &
                                                  & (1.+PRTM(IIJB:IIJE,1:IKT)))
  ZVARL(IIJB:IIJE,1:IKT)=ZTHSM_M(IIJB:IIJE,1:IKT)+PTSTEP*ZTHSDT(IIJB:IIJE,1:IKT)
  ZFLXCOR(IIJB:IIJE,1:IKT)=ZFLXZTHSMF(IIJB:IIJE,1:IKT)
  !$mnh_end_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
  CALL MF_FCT_STEP(D, IBOUND, PTSTEP, 0., ZEMF, ZONE, PRHODJ, ZTHSM_M, ZVARL, ZFLXZTHSMF)
  !$mnh_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
  ZTHSDT(IIJB:IIJE,1:IKT)=(ZVARL(IIJB:IIJE,1:IKT)-ZTHSM_M(IIJB:IIJE,1:IKT))/PTSTEP
  ! Correction of the output ThetaL flux (approximation)
  PFLXZTHLMF(IIJB:IIJE,1:IKT)=PFLXZTHLMF(IIJB:IIJE,1:IKT)+(ZFLXZTHSMF(IIJB:IIJE,1:IKT)-ZFLXCOR(IIJB:IIJE,1:IKT))/ &
                                                       & (1.+PARAMMF%XLAMBDA_MF*ZQTM(IIJB:IIJE,1:IKT))
  ! Rt
  ZVARL(IIJB:IIJE,1:IKT)=PRTM(IIJB:IIJE,1:IKT)+PTSTEP*PRTDT(IIJB:IIJE,1:IKT)
  !$mnh_end_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
  CALL MF_FCT_STEP(D, IBOUND, PTSTEP, 0., ZEMF, ZONE, PRHODJ, PRTM, ZVARL, PFLXZRMF)
  !$mnh_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
  PRTDT(IIJB:IIJE,1:IKT)=(ZVARL(IIJB:IIJE,1:IKT)-PRTM(IIJB:IIJE,1:IKT))/PTSTEP
  !$mnh_end_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
  ! ThetaL from Theta S and Rt (same formula as above)
  DO JK=IKB,IKE,IKL
    DO JIJ=IIJB,IIJE
      ZQTDT(JIJ,JK) = PRTDT(JIJ,JK)/(1.+ ZRTM_F(JIJ,JK)*ZRTM_F(JIJ,JK))
      PTHLDT(JIJ,JK) = ZTHSDT(JIJ,JK)/(1.+PARAMMF%XLAMBDA_MF*ZQTM(JIJ,JK)) - &
                     & ZTHLM_F(JIJ,JK)*PARAMMF%XLAMBDA_MF*ZQTDT(JIJ,JK)
    ENDDO
  ENDDO
  !
  IF (PARAMMF%LMIXUV) THEN
    !$mnh_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
    ZVARL(IIJB:IIJE,1:IKT)=PUM(IIJB:IIJE,1:IKT)+PTSTEP*PUDT(IIJB:IIJE,1:IKT)
    !$mnh_end_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
    CALL MF_FCT_STEP(D, IBOUND_UV, PTSTEP, 0., ZEMF, ZONE, PRHODJ, PUM, ZVARL, PFLXZUMF)
    !$mnh_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
    PUDT(IIJB:IIJE,1:IKT)=(ZVARL(IIJB:IIJE,1:IKT)-PUM(IIJB:IIJE,1:IKT))/PTSTEP
    ZVARL(IIJB:IIJE,1:IKT)=PVM(IIJB:IIJE,1:IKT)+PTSTEP*PVDT(IIJB:IIJE,1:IKT)
    !$mnh_end_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
    CALL MF_FCT_STEP(D, IBOUND_UV, PTSTEP, 0., ZEMF, ZONE, PRHODJ, PVM, ZVARL, PFLXZVMF)
    !$mnh_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
    PVDT(IIJB:IIJE,1:IKT)=(ZVARL(IIJB:IIJE,1:IKT)-PVM(IIJB:IIJE,1:IKT))/PTSTEP
    !$mnh_end_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
  ENDIF
  !
  IF (PARAMMF%LMIXTKE) THEN
    !$mnh_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
    ZVARL(IIJB:IIJE,1:IKT)=PTKEM(IIJB:IIJE,1:IKT)+PTSTEP*PTKEDT(IIJB:IIJE,1:IKT)
    !$mnh_end_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
    CALL MF_FCT_STEP(D, IBOUND, PTSTEP, 0., ZEMF, ZONE, PRHODJ, PTKEM, ZVARL, PFLXZTKEMF)
    !$mnh_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
    PTKEDT(IIJB:IIJE,1:IKT)=(ZVARL(IIJB:IIJE,1:IKT)-PTKEM(IIJB:IIJE,1:IKT))/PTSTEP
    !$mnh_end_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
  ENDIF
ENDIF
!
IF (LHOOK) CALL DR_HOOK('MF_TURB_EXPL',1,ZHOOK_HANDLE)
END SUBROUTINE MF_TURB_EXPL
END MODULE MODE_MF_TURB_EXPL
