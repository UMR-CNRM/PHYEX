!MNH_LIC Copyright 1994-2026 CNRS, Meteo-France and Universite Paul Sabatier
!MNH_LIC This is part of the Meso-NH software governed by the CeCILL-C licence
!MNH_LIC version 1. See LICENSE, CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt
!MNH_LIC for details. version 1.
!-----------------------------------------------------------------
MODULE MODE_TURB_HOR_UV
IMPLICIT NONE
CONTAINS
!     ################################################################
      SUBROUTINE TURB_HOR_UV(D, TURBN,TLES,KSPLT,OFLAT,O2D,          &
                      TPFILE,                                        &
                      PK,PINV_DXX,PINV_DYY,PINV_DZZ,PMZM_PRHODJ,     &
                      PDXX,PDYY,PDZZ,PDZX,PDZY,                      &
                      PDIRCOSZW,                                     &
                      PCOSSLOPE,PSINSLOPE,                           &
                      PRHODJ,                                        &
                      PCDUEFF,PTAU11M,PTAU12M,PTAU22M,PTAU33M,       &
                      PUM,PVM,PUSLOPEM,PVSLOPEM,                     &
                      PTURB_SPP,PDP,                                 &
                      PRUS,PRVS                                      )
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
!!                     Nov  06, 2002 (V. Masson) LES budgets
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
#ifdef MNH_COMPILER_CCE
!$mnh_undef(LOOP)
!$mnh_undef(OPENACC)
#endif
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
TYPE(TFILEDATA),          INTENT(INOUT) ::  TPFILE       ! Output file
LOGICAL,                  INTENT(IN)    ::  OFLAT        ! Logical for zero ororography
LOGICAL,                  INTENT(IN)    ::  O2D          ! Logical for 2D model version (modd_conf)
!
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    ::  PK          ! Turbulent diffusion doef.
                                                        ! PK = PLM * SQRT(PTKEM)
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    ::  PINV_DXX    ! 1./PDXX
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    ::  PINV_DYY    ! 1./PDYY
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    ::  PINV_DZZ    ! 1./PDZZ
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    ::  PMZM_PRHODJ ! MZM(PRHODJ)
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    ::  PDXX, PDYY, PDZZ, PDZX, PDZY
                                                         ! Metric coefficients
REAL, DIMENSION(D%NIJT),     INTENT(IN)    ::  PDIRCOSZW
! Director Cosinus along z directions at surface w-point
REAL, DIMENSION(D%NIJT),   INTENT(IN)   ::  PCOSSLOPE       ! cosinus of the angle
                                      ! between i and the slope vector
REAL, DIMENSION(D%NIJT),   INTENT(IN)   ::  PSINSLOPE       ! sinus of the angle
                                      ! between i and the slope vector
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    ::  PRHODJ       ! density * grid volume
!
REAL, DIMENSION(D%NIJT),   INTENT(IN)   ::  PCDUEFF      ! Cd * || u || at time t
REAL, DIMENSION(D%NIJT),   INTENT(IN)   ::  PTAU11M      ! <uu> in the axes linked
       ! to the maximum slope direction and the surface normal and the binormal
       ! at time t - dt
REAL, DIMENSION(D%NIJT),   INTENT(IN)   ::  PTAU12M      ! <uv> in the same axes
REAL, DIMENSION(D%NIJT),   INTENT(IN)   ::  PTAU22M      ! <vv> in the same axes
REAL, DIMENSION(D%NIJT),   INTENT(IN)   ::  PTAU33M      ! <ww> in the same axes
!
! Variables at t-1
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    ::  PUM,PVM
REAL, DIMENSION(D%NIJT),      INTENT(IN)   ::  PUSLOPEM     ! wind component along the
                                     ! maximum slope direction
REAL, DIMENSION(D%NIJT),      INTENT(IN)   ::  PVSLOPEM     ! wind component along the
                                     ! direction normal to the maximum slope one
!
REAL, DIMENSION(D%NIJT,D%NKT,NTURB_S),          INTENT(IN)  ::  PTURB_SPP    ! SPP for turbulence
!
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(INOUT) ::  PRUS, PRVS   ! var. at t+1 -split-
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(INOUT) ::  PDP          ! TKE production terms
!
!
!
!*       0.2  declaration of local variables
!
REAL, DIMENSION(D%NIJT,D%NKT) :: ZFLX,ZWORK ! work arrays
!
REAL, DIMENSION(D%NIJT) :: ZDIRSINZW
      ! sinus of the angle between the vertical and the normal to the orography
INTEGER             :: IKB,IKE,IIJT,IKT, JIJ,JK
                                    ! Index values for the Beginning and End
                                    ! mass points of the domain
!
REAL, DIMENSION(D%NIJT,D%NKT)  :: GY_U_UV_PUM
REAL, DIMENSION(D%NIJT,D%NKT)  :: GX_V_UV_PVM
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
IKE = SIZE(PUM,2)-JPVEXT
IIJT=D%NIJT
IKT=D%NKT
!
!$acc kernels
!$mnh_expand_array(JIJ=1:IIJT)
ZDIRSINZW(1:IIJT) = SQRT( 1. - PDIRCOSZW(1:IIJT)**2 )
!$mnh_end_expand_array(JIJ=1:IIJT)
!$acc end kernels
!
GX_V_UV_PVM = GX_V_UV(OFLAT,PVM,PINV_DXX,PINV_DZZ,PDZX)
IF (.NOT. O2D) GY_U_UV_PUM = GY_U_UV(OFLAT,PUM,PINV_DYY,PINV_DZZ,PDZY)
!
!
!*      12.   < U'V'>
!             -------
!
!
IF (.NOT. O2D) THEN
  ZFLX(:,:)= - PTURB_SPP(:,:,NCMFS) * MYM(MXM(PK)) *                           &
          (GY_U_UV_PUM + GX_V_UV_PVM)
ELSE
  ZFLX(:,:)= - PTURB_SPP(:,:,NCMFS) * MYM(MXM(PK)) *                           &
          (GX_V_UV_PVM)
END IF
!
!$acc kernels
!$mnh_expand_array(JIJ=1:IIJT)
ZFLX(1:IIJT,IKE+1)= ZFLX(1:IIJT,IKE)
!$mnh_end_expand_array(JIJ=1:IIJT)
!$acc end kernels
!
!
! Compute the correlation at the first physical level with the following
! hypothesis du/dz vary in 1/z and w=0 at the ground
ZFLX(:,IKB)   = - PTURB_SPP(:,IKB,NCMFS) * MYM2D(MXM2D(PK(:,IKB))) *  (     &
  ( DYM2D( PUM(:,IKB) )                                        &
   -MYM2D( (PUM(:,IKB+1)-PUM(:,IKB))                   &
        *(MXM2D(PINV_DZZ(:,IKB+1))+MXM2D(PINV_DZZ(:,IKB))))&
    *0.5*MXM2D(PDZY(:,IKB+1)+PDZY(:,IKB))            &
  ) * MXM2D(PINV_DYY(:,IKB))                                   &
 +( DXM2D( PVM(:,IKB) )                                        &
   -MXM2D( (PVM(:,IKB+1)-PVM(:,IKB))                   &
        *(MYM2D(PINV_DZZ(:,IKB+1))+MYM2D(PINV_DZZ(:,IKB))))&
    *0.5*MYM2D(PDZX(:,IKB+1)+PDZX(:,IKB))            &
  ) * MYM2D(PINV_DXX(:,IKB))                                 )
!
! extrapolates this flux under the ground with the surface flux
!$acc kernels present_cr(ZFLX,ZDIRSINZW)
!$mnh_expand_array(JIJ=1:IIJT)
ZFLX(1:IIJT,IKB-1) =                                                           &
   PTAU11M(1:IIJT) * PCOSSLOPE(1:IIJT) * PSINSLOPE(1:IIJT) * PDIRCOSZW(1:IIJT)**2         &
  +PTAU12M(1:IIJT) * (PCOSSLOPE(1:IIJT)**2 - PSINSLOPE(1:IIJT)**2) *                   &
                  PDIRCOSZW(1:IIJT)**2                                           &
  -PTAU22M(1:IIJT) * PCOSSLOPE(1:IIJT) * PSINSLOPE(1:IIJT)                             &
  +PTAU33M(1:IIJT) * PCOSSLOPE(1:IIJT) * PSINSLOPE(1:IIJT) * ZDIRSINZW(1:IIJT)**2         &
  -PCDUEFF(1:IIJT) * (                                                           &
    2. * PUSLOPEM(1:IIJT) * PCOSSLOPE(1:IIJT) * PSINSLOPE(1:IIJT) *                    &
          PDIRCOSZW(1:IIJT) * ZDIRSINZW(1:IIJT)                                     &
    +PVSLOPEM(1:IIJT) * (PCOSSLOPE(1:IIJT)**2 - PSINSLOPE(1:IIJT)**2) * ZDIRSINZW(1:IIJT) &
                   )
!
!$mnh_end_expand_array(JIJ=1:IIJT)
!$acc end kernels
!
ZFLX(:,IKB-1) = 2. * MXM2D( MYM2D( ZFLX(:,IKB-1) ) )  &
                   - ZFLX(:,IKB)
!
! stores  <U V>
IF ( TPFILE%LOPENED .AND. TURBN%LTURB_FLX ) THEN
  TZFIELD = TFIELDMETADATA(      &
    CMNHNAME   = 'UV_FLX',       &
    CSTDNAME   = '',             &
    CLONGNAME  = 'UV_FLX',       &
    CUNITS     = 'm2 s-2',       &
    CDIR       = 'XY',           &
    CCOMMENT   = 'X_Y_Z_UV_FLX', &
    NGRID      = 5,              &
    NTYPE      = TYPEREAL,       &
    NDIMS      = 3,              &
    LTIMEDEP   = .TRUE.          )
!$acc update self(ZFLX)
  CALL IO_FIELD_WRITE_PHY(D,TPFILE,TZFIELD,ZFLX)
END IF
!
!
!
!computation of the source for rho*V due to this flux
IF (.NOT. OFLAT) THEN
  PRUS(:,:) = PRUS(:,:)                                &
              - DYF(ZFLX * MXM(MYM(PRHODJ) * PINV_DYY) )          &
              + DZF( MYF( MZM(ZFLX)*MXM(PDZY*MZM(PINV_DYY)))   &
                    * MXM(PMZM_PRHODJ * PINV_DZZ) )
ELSE
  PRUS(:,:) = PRUS(:,:) - DYF(ZFLX * MXM(MYM(PRHODJ) * PINV_DYY) )
END IF
!
!computation of the source for rho*V due to this flux
IF (.NOT. OFLAT) THEN
  PRVS(:,:) = PRVS(:,:)                             &
                - DXF(ZFLX * MYM(MXM(PRHODJ) * PINV_DXX) )     &
                + DZF( MXF( MZM(ZFLX)*MYM(PDZX*MZM(PINV_DXX))) &
                      * MYM(PMZM_PRHODJ * PINV_DZZ) )
ELSE
  PRVS(:,:) = PRVS(:,:) - DXF(ZFLX * MYM(MXM(PRHODJ) * PINV_DXX) )
END IF
!
IF (KSPLT==1) THEN
  !
  !Contribution to the dynamic production of TKE:
  !
  IF (.NOT. O2D) THEN
    ZWORK(:,:) = - MXF( MYF( ZFLX *                                &
       (GY_U_UV_PUM + GX_V_UV_PVM) ) )
  ELSE
    ZWORK(:,:) = - MXF( MYF( ZFLX *                                &
       (GX_V_UV_PVM) ) )
  ENDIF
  !
  ! evaluate the dynamic production at w(IKB+1) in PDP(IKB)
  !
  ZWORK(:,IKB) =  -                                             &
     MXF2D ( MYF2D( 0.5 * (ZFLX(:,IKB+1)+ZFLX(:,IKB)) ) )   &
   *(MXF2D ( MYF2D(                                                       &
       DYM2D( 0.5 * (PUM(:,IKB+1)+PUM(:,IKB))  )          &
      / MXM2D( 0.5*(PDYY(:,IKB)+PDYY(:,IKB+1)) )          &
      +DXM2D( 0.5 * (PVM(:,IKB+1)+PVM(:,IKB))  )          &
      / MYM2D( 0.5*(PDXX(:,IKB)+PDXX(:,IKB+1)) )          &
         )    )                                                       &
    -MXF2D( (PUM(:,IKB+1)-PUM(:,IKB)) /                   &
              MXM2D(PDZZ(:,IKB+1)) * PDZY(:,IKB+1)      &
        ) / MYF2D(MXM2D( 0.5*(PDYY(:,IKB)+PDYY(:,IKB+1)) ) )&
    -MYF2D( (PVM(:,IKB+1)-PVM(:,IKB)) /                   &
              MYM2D(PDZZ(:,IKB+1)) * PDZX(:,IKB+1)      &
        ) / MXF2D(MYM2D( 0.5*(PDXX(:,IKB)+PDXX(:,IKB+1)) ) )&
    )
  !
  ! dynamic production
  !$acc kernels present_crm(PDP)
  !$mnh_expand_array(JIJ=1:IIJT,JK=1:IKT)
  PDP(1:IIJT,1:IKT) = PDP(1:IIJT,1:IKT) + ZWORK(1:IIJT,1:IKT)
  !$mnh_end_expand_array(JIJ=1:IIJT,JK=1:IKT)
  !$acc end kernels
  !
END IF
!
! Storage in the LES configuration
!
IF (TLES%LLES_CALL .AND. KSPLT==1) THEN
  CALL SECOND_MNH(ZTIME1)
  CALL LES_MEAN_SUBGRID_PHY(D, TLES, MXF(MYF(ZFLX)), TLES%X_LES_SUBGRID_UV )
  CALL LES_MEAN_SUBGRID_PHY(D, TLES, MXF(MYF(GY_U_UV(OFLAT,PUM,PINV_DYY,PINV_DZZ,PDZY)*ZFLX)), &
                            TLES%X_LES_RES_ddxa_U_SBG_UaU , .TRUE.)
  CALL LES_MEAN_SUBGRID_PHY(D, TLES, MXF(MYF(GX_V_UV(OFLAT,PVM,PINV_DXX,PINV_DZZ,PDZX)*ZFLX)), &
                            TLES%X_LES_RES_ddxa_V_SBG_UaV , .TRUE.)
  CALL SECOND_MNH(ZTIME2)
  TLES%XTIME_LES = TLES%XTIME_LES + ZTIME2 - ZTIME1
END IF
!
!
CONTAINS
INCLUDE "shugrad.h"
END SUBROUTINE TURB_HOR_UV
END MODULE MODE_TURB_HOR_UV
