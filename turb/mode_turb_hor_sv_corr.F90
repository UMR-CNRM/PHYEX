!MNH_LIC Copyright 2002-2026 CNRS, Meteo-France and Universite Paul Sabatier
!MNH_LIC This is part of the Meso-NH software governed by the CeCILL-C licence
!MNH_LIC version 1. See LICENSE, CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt
!MNH_LIC for details. version 1.
MODULE MODE_TURB_HOR_SV_CORR
IMPLICIT NONE
CONTAINS
      SUBROUTINE TURB_HOR_SV_CORR(D,CST,CSTURB,TURBN,TLES,KSV,KSV_LGBEG,KSV_LGEND,&
                      KRR,KRRL,KRRI,OOCEAN,OCOMPUTE_SRC,OBLOWSNOW,   &
                      ONOMIXLG,O2D,OFLAT,                            &
                      PDZX,PDZY,PINV_DXX,PINV_DYY,PINV_DZZ,PRSNOW,               &
                      PLM,PLEPS,PTKEM,PTHVREF,                       &
                      PTHLM,PRM,                                     &
                      PLOCPEXNM,PATHETA,PAMOIST,PSRCM,               &
                      PWM,PSVM,PTURB_SPP                             )
!     ################################################################
!
!
!!****  *TURB_HOR_SV_CORR*  computes subgrid Sv2 and SvThv terms
!!
!!    PURPOSE
!!    -------
!!
!!     see TURB_HOR
!!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!
!!      V. Masson               * Meteo-France *
!!
!!    MODIFICATIONS
!!    -------------
!!   Original  06/11/02
!!      JP Pinty       Feb 20, 2003 Add PFRAC_ICE
!! --------------------------------------------------------------------------
!
!*      0. DECLARATIONS
!          ------------
!
USE MODD_CST, ONLY: CST_t
USE MODD_CTURB, ONLY : CSTURB_t
USE MODD_TURB_n, ONLY: TURB_t, NCSHF, NCHF, NTURB_S
USE MODD_DIMPHYEX,   ONLY: DIMPHYEX_t
USE MODD_LES, ONLY: TLES_t
!
USE MODI_LES_MEAN_SUBGRID_PHY, ONLY: LES_MEAN_SUBGRID_PHY
USE MODE_EMOIST, ONLY: EMOIST
USE MODE_ETHETA, ONLY: ETHETA
!
USE MODI_SECOND_MNH, ONLY: SECOND_MNH
USE MODE_GRADIENT_M_PHY, ONLY: GX_M_M_PHY, GY_M_M_PHY
USE MODE_SHUMAN_PHY, ONLY: MZF_PHY
!
IMPLICIT NONE
!
!
!*       0.1  declaration of arguments
!
!
!
TYPE(DIMPHYEX_t),         INTENT(IN)    ::  D
TYPE(CST_t),              INTENT(IN)    ::  CST
TYPE(CSTURB_t),           INTENT(IN)    ::  CSTURB
TYPE(TURB_t),             INTENT(IN)    :: TURBN
TYPE(TLES_t),             INTENT(INOUT) :: TLES          ! modd_les structure
INTEGER,                  INTENT(IN)    ::  KRR          ! number of moist var.
INTEGER,                  INTENT(IN)    ::  KRRL         ! number of liquid var.
INTEGER,                  INTENT(IN)    ::  KRRI         ! number of ice var.
INTEGER,                  INTENT(IN)    ::  KSV,KSV_LGBEG,KSV_LGEND ! number of sv var.
LOGICAL,                  INTENT(IN)    ::  OOCEAN       ! switch for Ocean model version
LOGICAL,                  INTENT(IN)    ::  OFLAT        ! Logical for zero ororography
LOGICAL,                  INTENT(IN)    ::  OCOMPUTE_SRC ! flag to define dimensions of SIGS and SRCT variables
LOGICAL,                  INTENT(IN)    ::  OBLOWSNOW    ! switch to activate pronostic blowing snow
LOGICAL,                  INTENT(IN)    ::  ONOMIXLG     ! to use turbulence for lagrangian variables (modd_conf)
LOGICAL,                  INTENT(IN)    ::  O2D          ! Logical for 2D model version (modd_conf)
REAL,                     INTENT(IN)    ::  PRSNOW       ! Ratio for diffusion coeff. scalar (blowing snow)
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    ::   PDZX, PDZY, PINV_DXX, PINV_DYY, PINV_DZZ
                                                         ! Metric coefficients
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    ::  PLM          ! mixing length
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    ::  PLEPS        ! dissipative length
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    ::  PTKEM        ! tke
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    ::  PTHVREF      ! reference Thv
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    ::  PTHLM        ! potential temperature at t-Delta t
REAL, DIMENSION(D%NIJT,D%NKT,KRR), INTENT(IN)  ::  PRM          ! Mixing ratios at t-Delta t
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    ::  PLOCPEXNM    ! Lv(T)/Cp/Exnref at time t-1
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    ::  PATHETA      ! coefficients between
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    ::  PAMOIST      ! s and Thetal and Rnp
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    ::  PSRCM        ! normalized
                  ! 2nd-order flux s'r'c/2Sigma_s2 at t-1 multiplied by Lambda_3
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    ::  PWM          ! w at t-1
REAL, DIMENSION(D%NIJT,D%NKT,KSV), INTENT(IN)    ::  PSVM         ! scalar var. at t-1
REAL, DIMENSION(D%NIJT,D%NKT,NTURB_S), INTENT(IN) ::  PTURB_SPP    ! SPP for turbulence
!
!
!
!*       0.2  declaration of local variables
!
REAL, DIMENSION(D%NIJT,D%NKT)       &
                                     :: ZFLX, ZA, ZWKLES
!
INTEGER             :: JSV          ! loop counter
INTEGER             :: IKU, IIJT, IKT
!
REAL :: ZTIME1, ZTIME2
!
REAL :: ZCSVD  = 1.2  ! constant for scalar variance dissipation
REAL :: ZCTSVD = 2.4  ! constant for temperature - scalar covariance dissipation
REAL :: ZCQSVD = 2.4  ! constant for humidity - scalar covariance dissipation
!
INTEGER :: JIJ
INTEGER :: JK
REAL, DIMENSION(D%NIJT, D%NKT) :: ZWORKSHUGRAD_3D_1
REAL, DIMENSION(D%NIJT, D%NKT) :: ZWORKSHUGRAD_3D_2
REAL, DIMENSION(D%NIJT, D%NKT) :: ZWORKSHUGRAD_3D_3
REAL, DIMENSION(D%NIJT, D%NKT) :: ZWORKSHUGRAD_3D_4
REAL, DIMENSION(D%NIJT,D%NKT) :: ZCSV !constant (possibly perturbed) for the scalar flux
! ---------------------------------------------------------------------------
!
IKU=SIZE(PTKEM,2)
IIJT=D%NIJT
IKT=D%NKT
CALL SECOND_MNH(ZTIME1)
!
IF(OBLOWSNOW) THEN
! See Vionnet (PhD, 2012) for a complete discussion around the value of the Schmidt number for blowing snow variables
  ZCSV(:,:)=PTURB_SPP(:,:,NCHF)/PRSNOW
ELSE
  ZCSV(:,:)=PTURB_SPP(:,:,NCHF)
ENDIF
!
DO JSV=1,KSV
!
  IF (ONOMIXLG .AND. JSV >= KSV_LGBEG .AND. JSV<= KSV_LGEND) CYCLE
  !
  ! variance Sv2
  !
  IF (TLES%LLES_CALL) THEN
    IF (.NOT. O2D) THEN
      CALL GX_M_M_PHY(D, OFLAT, PSVM(:,:,JSV), PINV_DXX, PINV_DZZ, PDZX, ZWORKSHUGRAD_3D_1)
      CALL GY_M_M_PHY(D, OFLAT, PSVM(:,:,JSV), PINV_DYY, PINV_DZZ, PDZY, ZWORKSHUGRAD_3D_2)
      
      DO JK=1, D%NKT
        DO JIJ=1, D%NIJT
          ZFLX(JIJ, JK) =  ZCSV(JIJ, JK) / ZCSVD * PLM(JIJ, JK) * PLEPS(JIJ, JK) *   &
             (  ZWORKSHUGRAD_3D_1(JIJ, JK)**2             &
              + ZWORKSHUGRAD_3D_2(JIJ, JK)**2 )
        END DO
      END DO
      
    ELSE
      CALL GX_M_M_PHY(D, OFLAT, PSVM(:,:,JSV), PINV_DXX, PINV_DZZ, PDZX, ZWORKSHUGRAD_3D_1)
      
      DO JK=1, D%NKT
        DO JIJ=1, D%NIJT
          ZFLX(JIJ, JK) =  ZCSV(JIJ, JK) / ZCSVD * PLM(JIJ, JK) * PLEPS(JIJ, JK) *   &
                ZWORKSHUGRAD_3D_1(JIJ, JK)**2
        END DO
      END DO
      
    END IF
    ZWKLES = -2.*ZCSVD*SQRT(PTKEM)*ZFLX/PLEPS
CALL LES_MEAN_SUBGRID_PHY(D, TLES, ZWKLES, &
                               TLES%X_LES_SUBGRID_DISS_Sv2(:,:,:,JSV), .TRUE. )
    CALL MZF_PHY(D, PWM, ZWORKSHUGRAD_3D_1)
    
    DO JK=1, D%NKT
      DO JIJ=1, D%NIJT
        ZWKLES(JIJ, JK) = ZWORKSHUGRAD_3D_1(JIJ, JK)*ZFLX(JIJ, JK)
      END DO
    END DO
    
    CALL LES_MEAN_SUBGRID_PHY(D, TLES, ZWKLES, TLES%X_LES_RES_W_SBG_Sv2(:,:,:,JSV), .TRUE. )
  END IF
  !
  ! covariance SvThv
  !
  IF (TLES%LLES_CALL) THEN
    CALL ETHETA(D,CST,KRR,KRRI,PTHLM,PRM,PLOCPEXNM,PATHETA,PSRCM,OOCEAN,OCOMPUTE_SRC,ZA)
    IF (.NOT. O2D) THEN
      CALL GX_M_M_PHY(D, OFLAT, PTHLM, PINV_DXX, PINV_DZZ, PDZX, ZWORKSHUGRAD_3D_1)
      CALL GX_M_M_PHY(D, OFLAT, PSVM(:,:,JSV), PINV_DXX, PINV_DZZ, PDZX, ZWORKSHUGRAD_3D_2)
      CALL GY_M_M_PHY(D, OFLAT, PTHLM, PINV_DYY, PINV_DZZ, PDZY, ZWORKSHUGRAD_3D_3)
      CALL GY_M_M_PHY(D, OFLAT, PSVM(:,:,JSV), PINV_DYY, PINV_DZZ, PDZY, ZWORKSHUGRAD_3D_4)
      
      DO JK=1, D%NKT
        DO JIJ=1, D%NIJT
          ZFLX(JIJ, JK)=  PLM(JIJ, JK) * PLEPS(JIJ, JK)                                          &
              *  (  ZWORKSHUGRAD_3D_1(JIJ, JK) * ZWORKSHUGRAD_3D_2(JIJ, JK)  &
                  + ZWORKSHUGRAD_3D_3(JIJ, JK) * ZWORKSHUGRAD_3D_4(JIJ, JK)  &
                 ) * (PTURB_SPP(JIJ, JK, NCSHF)+ZCSV(JIJ, JK)) / (2.*ZCTSVD)
        END DO
      END DO
      
    ELSE
      CALL GX_M_M_PHY(D, OFLAT, PSVM(:,:,JSV), PINV_DXX, PINV_DZZ, PDZX, ZWORKSHUGRAD_3D_1)
      CALL GX_M_M_PHY(D, OFLAT, PTHLM, PINV_DXX, PINV_DZZ, PDZX, ZWORKSHUGRAD_3D_2)
      
      DO JK=1, D%NKT
        DO JIJ=1, D%NIJT
          ZFLX(JIJ, JK)=  PLM(JIJ, JK) * PLEPS(JIJ, JK)                                          &
                  * ZWORKSHUGRAD_3D_2(JIJ, JK) * ZWORKSHUGRAD_3D_1(JIJ, JK)  &
                  * (PTURB_SPP(JIJ, JK, NCSHF)+ZCSV(JIJ, JK)) / (2.*ZCTSVD)
        END DO
      END DO
      
    END IF
    ZWKLES = ZA*ZFLX
    CALL LES_MEAN_SUBGRID_PHY(D, TLES, ZWKLES, TLES%X_LES_SUBGRID_SvThv(:,:,:,JSV) , .TRUE.)
    ZWKLES = -CST%XG/PTHVREF/3.*ZA*ZFLX
    CALL LES_MEAN_SUBGRID_PHY(D, TLES, ZWKLES, TLES%X_LES_SUBGRID_SvPz(:,:,:,JSV), .TRUE. )
    !
    IF (KRR>=1) THEN
      CALL  EMOIST(D,CST,KRR,KRRI,PTHLM,PRM,PLOCPEXNM,PAMOIST,PSRCM,OOCEAN,ZA)
      IF (.NOT. O2D) THEN
        CALL GX_M_M_PHY(D, OFLAT, PRM(:,:,1), PINV_DXX, PINV_DZZ, PDZX, ZWORKSHUGRAD_3D_1)
        CALL GX_M_M_PHY(D, OFLAT, PSVM(:,:,JSV), PINV_DXX, PINV_DZZ, PDZX, ZWORKSHUGRAD_3D_2)
        CALL GY_M_M_PHY(D, OFLAT, PRM(:,:,1), PINV_DYY, PINV_DZZ, PDZY, ZWORKSHUGRAD_3D_3)
        CALL GY_M_M_PHY(D, OFLAT, PSVM(:,:,JSV), PINV_DYY, PINV_DZZ, PDZY, ZWORKSHUGRAD_3D_4)
        
        DO JK=1, D%NKT
          DO JIJ=1, D%NIJT
            ZFLX(JIJ, JK)=  PLM(JIJ, JK) * PLEPS(JIJ, JK)                                                 &
                *  (  ZWORKSHUGRAD_3D_1(JIJ, JK) * ZWORKSHUGRAD_3D_2(JIJ, JK)  &
                    + ZWORKSHUGRAD_3D_3(JIJ, JK) * ZWORKSHUGRAD_3D_4(JIJ, JK)  &
                   ) * (PTURB_SPP(JIJ, JK, NCHF)+ZCSV(JIJ, JK)) / (2.*ZCQSVD)
          END DO
        END DO
        
      ELSE
        CALL GX_M_M_PHY(D, OFLAT, PSVM(:,:,JSV), PINV_DXX, PINV_DZZ, PDZX, ZWORKSHUGRAD_3D_1)
        CALL GX_M_M_PHY(D, OFLAT, PRM(:,:,1), PINV_DXX, PINV_DZZ, PDZX, ZWORKSHUGRAD_3D_2)
        
        DO JK=1, D%NKT
          DO JIJ=1, D%NIJT
            ZFLX(JIJ, JK)=  PLM(JIJ, JK) * PLEPS(JIJ, JK)                                                 &
                    * ZWORKSHUGRAD_3D_2(JIJ, JK) * ZWORKSHUGRAD_3D_1(JIJ, JK)  &
                    * (PTURB_SPP(JIJ, JK, NCHF)+ZCSV(JIJ, JK)) / (2.*ZCQSVD)
          END DO
        END DO
        
      END IF
      ZWKLES = ZA*ZFLX
      CALL LES_MEAN_SUBGRID_PHY(D, TLES, ZWKLES, TLES%X_LES_SUBGRID_SvThv(:,:,:,JSV) , .TRUE.)
      ZWKLES = -CST%XG/PTHVREF/3.*ZA*ZFLX
      CALL LES_MEAN_SUBGRID_PHY(D, TLES, ZWKLES, TLES%X_LES_SUBGRID_SvPz(:,:,:,JSV), .TRUE. )
    END IF
  END IF
!
END DO    ! end loop JSV
!
CALL SECOND_MNH(ZTIME2)
TLES%XTIME_LES = TLES%XTIME_LES + ZTIME2 - ZTIME1
!
END SUBROUTINE TURB_HOR_SV_CORR
END MODULE MODE_TURB_HOR_SV_CORR

