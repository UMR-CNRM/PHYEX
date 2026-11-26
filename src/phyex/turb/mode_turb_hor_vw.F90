!MNH_LIC Copyright 1994-2026 CNRS, Meteo-France and Universite Paul Sabatier
!MNH_LIC This is part of the Meso-NH software governed by the CeCILL-C licence
!MNH_LIC version 1. See LICENSE, CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt
!MNH_LIC for details. version 1.
!-----------------------------------------------------------------
MODULE MODE_TURB_HOR_VW
IMPLICIT NONE
CONTAINS
      SUBROUTINE TURB_HOR_VW(D,TURBN,TLES,KSPLT,                     &
                      KRR,KSV,OFLAT,O2D,                             &
                      TPFILE,                                        &
                      PK,PINV_DYY,PINV_DZZ,PMZM_PRHODJ,              &
                      PDYY,PDZZ,PDZY,                                &
                      PRHODJ,PTHVREF,                                &
                      PVM,PWM,PTHLM,PRM,PSVM,                        &
                      PTKEM,PLM,PTURB_SPP,                           &
                      PDP,                                           &
                      PRVS,PRWS                                      )
!     ################################################################
!
!
!!****  *TURB_HOR* -routine to compute the source terms in the meso-NH
!!               model equations due to the non-vertical turbulent fluxes.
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
!!      Joan Cuxart             * INM and Meteo-France *
!!
!!    MODIFICATIONS
!!    -------------
!!                     Aug    , 1997 (V. Saravane) spliting of TURB_HOR
!!                     Nov  27, 1997 (V. Masson) clearing of the routine
!!                     Oct  18, 2000 (V. Masson) LES computations + OFLAT switch
!!                     Feb  14, 2001 (V. Masson and J. Stein) DZF bug on PRWS
!!                                   + remove the use of W=0 at the ground
!!                                   + extrapolation under the ground
!!                     Nov  06, 2002 (V. Masson) LES budgets
!!                     October 2009 (G. Tanguy) add ILENCH=LEN(YCOMMENT) after
!!                                              change of YCOMMENT
!!                     04/2016 (M.Moge) Use openACC directives to port the TURB part of Meso-NH on GPU
!!  Philippe Wautelet: 05/2016-04/2018: new data structures and calls for I/O
!! --------------------------------------------------------------------------
!
!*      0. DECLARATIONS
!          ------------
!
USE MODD_TURB_n, ONLY: TURB_t, NCMFS, NTURB_S
USE MODD_DIMPHYEX,       ONLY: DIMPHYEX_t
!
USE MODD_FIELD,          ONLY: TFIELDMETADATA, TYPEREAL
USE MODD_IO,             ONLY: TFILEDATA
USE MODD_PARAMETERS, ONLY: JPVEXT
USE MODD_LES, ONLY: TLES_t
!
USE MODE_IO_FIELD_WRITE_PHY, ONLY: IO_FIELD_WRITE_PHY
!
USE MODI_LES_MEAN_SUBGRID_PHY, ONLY: LES_MEAN_SUBGRID_PHY
!
USE MODI_SECOND_MNH, ONLY: SECOND_MNH
!
IMPLICIT NONE
!
!
!*       0.1  declaration of arguments
!
!
!
TYPE(DIMPHYEX_t),         INTENT(IN)    :: D
TYPE(TURB_t),             INTENT(IN)    :: TURBN
TYPE(TLES_t),             INTENT(INOUT) :: TLES          ! modd_les structure
INTEGER,                  INTENT(IN)    ::  KSPLT        ! split process index
INTEGER,                  INTENT(IN)    ::  KRR          ! number of moist var.
INTEGER,                  INTENT(IN)    ::  KSV          ! number of sv var.
LOGICAL,                  INTENT(IN)    ::  OFLAT        ! Logical for zero ororography
LOGICAL,                  INTENT(IN)    ::  O2D          ! Logical for 2D model version (modd_conf)
TYPE(TFILEDATA),          INTENT(INOUT) ::  TPFILE       ! Output file
!
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    ::  PK          ! Turbulent diffusion doef.
                                                        ! PK = PLM * SQRT(PTKEM)
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    ::  PINV_DYY    ! 1./PDYY
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    ::  PINV_DZZ    ! 1./PDZZ
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    ::  PMZM_PRHODJ ! MZM(PRHODJ)
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    ::  PDYY, PDZZ, PDZY
                                                         ! Metric coefficients
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    ::  PRHODJ       ! density * grid volume
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    ::  PTHVREF      ! ref. state VPT
!
! Variables at t-1
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    ::  PVM,PWM,PTHLM
REAL, DIMENSION(D%NIJT,D%NKT,KRR), INTENT(IN)    ::  PRM
REAL, DIMENSION(D%NIJT,D%NKT,KSV), INTENT(IN)    ::  PSVM
!
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    ::  PTKEM        ! TKE at time t- dt
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    ::  PLM          ! Turb. mixing length
REAL, DIMENSION(D%NIJT,D%NKT,NTURB_S),     INTENT(IN)  ::  PTURB_SPP    ! SPP for turbulence
!
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(INOUT) ::  PRVS, PRWS   ! var. at t+1 -split-
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(INOUT) ::  PDP          ! TKE production terms
!
!
!
!*       0.2  declaration of local variables
!
REAL, DIMENSION(D%NIJT,D%NKT)  :: ZFLX,ZWORK
    ! work arrays
!
INTEGER             :: IKB,IKE,IKU, IIJT, IKT
                                    ! Index values for the Beginning and End
                                    ! mass points of the domain
INTEGER             :: JSV,JIJ,JK          ! scalar loop counter
!
REAL, DIMENSION(D%NIJT,D%NKT)  :: GY_W_VW_PWM
!
REAL :: ZTIME1, ZTIME2
TYPE(TFIELDMETADATA) :: TZFIELD
!
!
! ---------------------------------------------------------------------------
!
!*       1.   PRELIMINARY COMPUTATIONS
!             ------------------------
!
!
IKB = 1+JPVEXT
IKE = SIZE(PWM,2)-JPVEXT
IKU = SIZE(PWM,2)
IIJT=D%NIJT
IKT=D%NKT
!
!
IF (.NOT. O2D) GY_W_VW_PWM = GY_W_VW(OFLAT,PWM,PINV_DYY,PINV_DZZ,PDZY)
!
!
!*      14.   < V'W'>
!             -------
!
! residual part of < V'W'> depending on dw/dy
!
IF (.NOT. O2D) THEN
  ZFLX(:,:) =                                                      &
    - PTURB_SPP(:,:,NCMFS) * MYM(MZM(PK)) * GY_W_VW_PWM
ELSE
!$acc kernels
!$mnh_expand_array(JIJ=1:IIJT,JK=1:IKT)
  ZFLX(1:IIJT,1:IKT) = 0.
!$mnh_end_expand_array(JIJ=1:IIJT,JK=1:IKT)
!$acc end kernels
END IF
!
!$acc kernels
!$mnh_expand_array(JIJ=1:IIJT)
ZFLX(:,IKE+1) = 0.  ! rigid wall condition => no turbulent flux
!
!
! Nullify the flux at the ground level because it has been fully taken into
! account in turb_ver and extrapolate the flux under the ground
ZFLX(:,IKB) = 0.
ZFLX(:,IKB-1)= 2.*ZFLX(:,IKB) - ZFLX(:,IKB+1)
!$mnh_end_expand_array(JIJ=1:IIJT)
!$acc end kernels
!
! stores  <V W>
IF ( TPFILE%LOPENED .AND. TURBN%LTURB_FLX ) THEN
  TZFIELD = TFIELDMETADATA(       &
    CMNHNAME   = 'VW_HFLX',       &
    CSTDNAME   = '',              &
    CLONGNAME  = 'VW_HFLX',       &
    CUNITS     = 'm2 s-2',        &
    CDIR       = 'XY',            &
    CCOMMENT   = 'X_Y_Z_VW_HFLX', &
    NGRID      = 7,               &
    NTYPE      = TYPEREAL,        &
    NDIMS      = 3,               &
    LTIMEDEP   = .TRUE.           )
!$acc update self(ZFLX)
  CALL IO_FIELD_WRITE_PHY(D,TPFILE,TZFIELD,ZFLX)
END IF
!
! compute the source for rho*V due to this residual flux ( the other part is
! taken into account in TURB_VER)
IF (.NOT. O2D) &
PRVS(:,:) = PRVS(:,:) - DZF( ZFLX* MYM( PMZM_PRHODJ ) * MYM ( PINV_DZZ ) )
!
!computation of the source for rho*W due to this flux
IF (.NOT. O2D) THEN
  IF (.NOT. OFLAT) THEN
    PRWS(:,:) = PRWS(:,:)                              &
          -DYF( MZM( MYM(PRHODJ) * PINV_DYY) * ZFLX)            &
          +DZM( PRHODJ * MYF( MZF( ZFLX*PDZY ) * PINV_DYY ) * MZF(PINV_DZZ) )
  ELSE
    PRWS(:,:) = PRWS(:,:) - DYF( MZM( MYM(PRHODJ) * PINV_DYY) * ZFLX)
  END IF
END IF
!
IF (KSPLT==1) THEN
  !
  !Contribution to the dynamic production of TKE:
  !
  IF (.NOT. O2D) THEN
    ZWORK(:,:) =-MZF( MYF( ZFLX *( GZ_V_VW(PVM,PINV_DZZ) + GY_W_VW_PWM ) ) )
  !
  !
  ! evaluate the dynamic production at w(IKB+1) in PDP(IKB)
    ZWORK(:,IKB) = - MYF2D (                                               &
       ZFLX(:,IKB+1) *                                                 &
     (   (PVM(:,IKB+1)-PVM(:,IKB)) * MYM2D(PINV_DZZ(:,IKB+1))  &
       + ( DYM2D( PWM(:,IKB+1) )                                         &
          -MYM2D(  (PWM(:,IKB+2)-PWM(:,IKB+1))                   &
                  /(PDZZ(:,IKB+2)+PDZZ(:,IKB+1))               &
                +(PWM(:,IKB+1)-PWM(:,IKB))                   &
                  /(PDZZ(:,IKB+1)+PDZZ(:,IKB))               &
              ) * PDZY(:,IKB+1)                                        &
         ) / (0.5*(PDYY(:,IKB+1)+PDYY(:,IKB)))                 &
     )                        )
  ENDIF
  !
  ! dynamic production computation
  IF (.NOT. O2D) THEN
    !$acc kernels
    !$mnh_expand_array(JIJ=1:IIJT,JK=1:IKT)
    PDP(1:IIJT,1:IKT) = PDP(1:IIJT,1:IKT) + ZWORK(1:IIJT,1:IKT)
    !$mnh_end_expand_array(JIJ=1:IIJT,JK=1:IKT)
    !$acc end kernels
  ENDIF
  !
END IF
!
! Storage in the LES configuration (addition to TURB_VER computation)
!
IF (TLES%LLES_CALL .AND. KSPLT==1) THEN
  CALL SECOND_MNH(ZTIME1)
  CALL LES_MEAN_SUBGRID_PHY(D, TLES, MZF(MYF(ZFLX)), TLES%X_LES_SUBGRID_WV , .TRUE. )
  CALL LES_MEAN_SUBGRID_PHY(D, TLES, MZF(MYF(GZ_V_VW(PVM,PINV_DZZ)*ZFLX)),&
                         TLES%X_LES_RES_ddxa_V_SBG_UaV , .TRUE.)
  CALL LES_MEAN_SUBGRID_PHY(D, TLES, MZF(MYF(GY_W_VW_PWM*ZFLX)),&
                         TLES%X_LES_RES_ddxa_W_SBG_UaW , .TRUE.)
  CALL LES_MEAN_SUBGRID_PHY(D, TLES, MXF(GY_M_V(OFLAT,PTHLM,PINV_DYY,PINV_DZZ,PDZY)*MZF(ZFLX)),&
                         TLES%X_LES_RES_ddxa_Thl_SBG_UaW , .TRUE.)
  IF (KRR>=1) THEN
    CALL LES_MEAN_SUBGRID_PHY(D, TLES, MXF(GY_M_V(OFLAT,PRM(:,:,1),PINV_DYY,PINV_DZZ,PDZY)*MZF(ZFLX)), &
                           TLES%X_LES_RES_ddxa_Rt_SBG_UaW , .TRUE.)
  END IF
  DO JSV=1,KSV
    CALL LES_MEAN_SUBGRID_PHY(D, TLES, MXF(GY_M_V(OFLAT,PSVM(:,:,JSV),PINV_DYY,PINV_DZZ,PDZY)*MZF(ZFLX)), &
                           TLES%X_LES_RES_ddxa_Sv_SBG_UaW(:,:,:,JSV), .TRUE.)
  END DO
  CALL SECOND_MNH(ZTIME2)
  TLES%XTIME_LES = TLES%XTIME_LES + ZTIME2 - ZTIME1
END IF
!
!
!
CONTAINS
INCLUDE "shugrad.h"
END SUBROUTINE TURB_HOR_VW
END MODULE MODE_TURB_HOR_VW
