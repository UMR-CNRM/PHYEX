MODULE MODI_SHALLOW_CONVECTION_PART2
INTERFACE
SUBROUTINE SHALLOW_CONVECTION_PART2(CVP_SHAL, CVPEXT, CST, D, NSV, CONVPAR,&
 KICE, OSETTADJ, PTADJS, PPABST, PZZ, PTT, PRVT, PRCT, PRIT, OCH1CONV, KCH1,&
 PCH1, PRDOCP, PTHT, PSTHV, PSTHES, ISDPL, ISPBL, ISLCL, PSTHLCL, PSTLCL,&
 PSRVLCL, PSWLCL, PSZLCL, PSTHVELCL, GTRIG1, PUMF, PTHC, PRVC, PRCC, PRIC, ICTL&
, IMINCTL, PPCH1TEN)

!$ACDC singlecolumn --nocreate-interface

USE MODD_CONVPAR, ONLY: CONVPAR_T
USE MODD_CONVPAR_SHAL, ONLY: CONVPAR_SHAL
USE MODD_CONVPAREXT, ONLY: CONVPAREXT
USE MODD_CST, ONLY: CST_T
USE MODD_DIMPHYEX, ONLY: DIMPHYEX_T
USE MODD_NSV, ONLY: NSV_T

IMPLICIT NONE
TYPE(CONVPAR_SHAL) ,INTENT(IN) :: CVP_SHAL
TYPE(CONVPAREXT) ,INTENT(IN) :: CVPEXT
TYPE(CST_T) ,INTENT(IN) :: CST
TYPE(DIMPHYEX_T) ,INTENT(IN) :: D
TYPE(NSV_T) ,INTENT(IN) :: NSV
TYPE(CONVPAR_T) ,INTENT(IN) :: CONVPAR
INTEGER ,INTENT(IN) :: KICE
LOGICAL ,INTENT(IN) :: OSETTADJ
REAL ,INTENT(IN) :: PTADJS
REAL ,DIMENSION(D%NIJT,D%NKT) ,INTENT(IN) :: PPABST
REAL ,DIMENSION(D%NIJT,D%NKT) ,INTENT(IN) :: PZZ
REAL ,DIMENSION(D%NIJT,D%NKT) ,INTENT(IN) :: PTT
REAL ,DIMENSION(D%NIJT,D%NKT) ,INTENT(IN) :: PRVT
REAL ,DIMENSION(D%NIJT,D%NKT) ,INTENT(IN) :: PRCT
REAL ,DIMENSION(D%NIJT,D%NKT) ,INTENT(IN) :: PRIT
LOGICAL ,INTENT(IN) :: OCH1CONV
INTEGER ,INTENT(IN) :: KCH1
REAL ,DIMENSION(D%NIJT,D%NKT,KCH1) ,INTENT(IN) :: PCH1

REAL ,INTENT(IN) :: PRDOCP
REAL ,DIMENSION(D%NIJT,D%NKT) ,INTENT(IN) :: PTHT,PSTHV,PSTHES
INTEGER ,DIMENSION(D%NIJT) ,INTENT(IN) :: ISDPL
INTEGER ,DIMENSION(D%NIJT) ,INTENT(IN) :: ISPBL
INTEGER ,DIMENSION(D%NIJT) ,INTENT(IN) :: ISLCL
REAL ,DIMENSION(D%NIJT) ,INTENT(IN) :: PSTHLCL
REAL ,DIMENSION(D%NIJT) ,INTENT(IN) :: PSTLCL
REAL ,DIMENSION(D%NIJT) ,INTENT(IN) :: PSRVLCL
REAL ,DIMENSION(D%NIJT) ,INTENT(IN) :: PSWLCL
REAL ,DIMENSION(D%NIJT) ,INTENT(IN) :: PSZLCL
REAL ,DIMENSION(D%NIJT) ,INTENT(IN) :: PSTHVELCL
LOGICAL ,DIMENSION(D%NIJT) ,INTENT(IN) :: GTRIG1
REAL ,DIMENSION(D%NIJT,D%NKT) ,INTENT(OUT) :: PUMF
REAL ,DIMENSION(D%NIJT,D%NKT) ,INTENT(OUT) :: PTHC
REAL ,DIMENSION(D%NIJT,D%NKT) ,INTENT(OUT) :: PRVC
REAL ,DIMENSION(D%NIJT,D%NKT) ,INTENT(OUT) :: PRCC
REAL ,DIMENSION(D%NIJT,D%NKT) ,INTENT(OUT) :: PRIC
INTEGER ,DIMENSION(D%NIJT) ,INTENT(OUT) :: ICTL
INTEGER ,DIMENSION(D%NIJT) ,INTENT(OUT) :: IMINCTL
REAL ,DIMENSION(D%NIJT,D%NKT,KCH1) ,INTENT(OUT) :: PPCH1TEN


END SUBROUTINE SHALLOW_CONVECTION_PART2
END INTERFACE
END MODULE MODI_SHALLOW_CONVECTION_PART2
SUBROUTINE SHALLOW_CONVECTION_PART2(CVP_SHAL, CVPEXT, CST, D, NSV,   &
                                    CONVPAR, KICE, OSETTADJ, PTADJS, &
                                    PPABST, PZZ, PTT, PRVT, PRCT,    &
                                    PRIT, OCH1CONV, KCH1,  PCH1,     &
                                    PRDOCP, PTHT, PSTHV, PSTHES,     &
                                    ISDPL, ISPBL, ISLCL, PSTHLCL,    &
                                    PSTLCL, PSRVLCL, PSWLCL, PSZLCL, &
                                    PSTHVELCL, GTRIG1, PUMF, PTHC,   &
                                    PRVC, PRCC, PRIC, ICTL, IMINCTL, &
                                    PPCH1TEN)

!$ACDC singlecolumn --nocreate-interface

USE YOMHOOK , ONLY : LHOOK, JPHOOK, DR_HOOK
USE MODD_CONVPAR, ONLY : CONVPAR_T
USE MODD_CONVPAR_SHAL, ONLY : CONVPAR_SHAL
USE MODD_CONVPAREXT, ONLY: CONVPAREXT
USE MODD_CST, ONLY: CST_T
USE MODD_DIMPHYEX, ONLY: DIMPHYEX_T
USE MODD_NSV, ONLY: NSV_T
USE MODE_CONVECT_CHEM_TRANSPORT, ONLY: CONVECT_CHEM_TRANSPORT
USE MODE_CONVECT_CLOSURE_SHAL, ONLY: CONVECT_CLOSURE_SHAL
USE MODE_CONVECT_UPDRAFT_SHAL, ONLY: CONVECT_UPDRAFT_SHAL

IMPLICIT NONE
!
!*       0.1   Declarations of dummy arguments :
!
!
TYPE(CONVPAR_SHAL)                              ,INTENT(IN)   :: CVP_SHAL
TYPE(CONVPAREXT)                                ,INTENT(IN)   :: CVPEXT
TYPE(CST_T)                                     ,INTENT(IN)   :: CST
TYPE(DIMPHYEX_T)                                ,INTENT(IN)   :: D
TYPE(NSV_T)                                     ,INTENT(IN)   :: NSV
TYPE(CONVPAR_T)                                 ,INTENT(IN)   :: CONVPAR
INTEGER                                         ,INTENT(IN)   :: KICE     ! flag for ice ( 1 = yes,
                                                         !                0 = no ice )
LOGICAL                                         ,INTENT(IN)   :: OSETTADJ ! logical to set convective
                                                         ! adjustment time by user
REAL                                            ,INTENT(IN)   :: PTADJS   ! user defined adjustment time
REAL               ,DIMENSION(D%NIJT,D%NKT)      ,INTENT(IN)   :: PPABST   ! grid scale pressure at t
REAL               ,DIMENSION(D%NIJT,D%NKT)      ,INTENT(IN)   :: PZZ      ! height of model layer (m)
                                                       ! tendency (K/s)
                                                       ! they are given a value of
                                                       ! 0 if no convection
REAL               ,DIMENSION(D%NIJT,D%NKT)      ,INTENT(IN)   :: PTT      ! grid scale temperature at t
REAL               ,DIMENSION(D%NIJT,D%NKT)      ,INTENT(IN)   :: PRVT     ! grid scale water vapor "
REAL               ,DIMENSION(D%NIJT,D%NKT)      ,INTENT(IN)   :: PRCT     ! grid scale r_c  "
REAL               ,DIMENSION(D%NIJT,D%NKT)      ,INTENT(IN)   :: PRIT     ! grid scale r_i "
                                                         ! velocity (m/s)
!
LOGICAL                                         ,INTENT(IN)   :: OCH1CONV ! include tracer transport
INTEGER                                         ,INTENT(IN)   :: KCH1     ! number of species
REAL               ,DIMENSION(D%NIJT,D%NKT,KCH1) ,INTENT(IN)   :: PCH1     ! grid scale chemical species

REAL                                            ,INTENT(IN)   :: PRDOCP  ! R_d/C_p
REAL               ,DIMENSION(D%NIJT,D%NKT)      ,INTENT(IN)   :: PTHT,PSTHV,PSTHES  ! grid scale theta, theta_v
INTEGER            ,DIMENSION(D%NIJT)            ,INTENT(IN)   :: ISDPL   ! index for parcel departure level
INTEGER            ,DIMENSION(D%NIJT)            ,INTENT(IN)   :: ISPBL   ! index for source layer top
INTEGER            ,DIMENSION(D%NIJT)            ,INTENT(IN)   :: ISLCL   ! index for lifting condensation level
REAL               ,DIMENSION(D%NIJT)            ,INTENT(IN)   :: PSTHLCL ! updraft theta at LCL/L
REAL               ,DIMENSION(D%NIJT)            ,INTENT(IN)   :: PSTLCL  ! updraft temp. at LCL
REAL               ,DIMENSION(D%NIJT)            ,INTENT(IN)   :: PSRVLCL ! updraft rv at LCL
REAL               ,DIMENSION(D%NIJT)            ,INTENT(IN)   :: PSWLCL  ! updraft w at LCL
REAL               ,DIMENSION(D%NIJT)            ,INTENT(IN)   :: PSZLCL  ! LCL height
REAL               ,DIMENSION(D%NIJT)            ,INTENT(IN)   :: PSTHVELCL! envir. theta_v at LCL
LOGICAL            ,DIMENSION(D%NIJT)            ,INTENT(IN)   :: GTRIG1  ! logical mask for convection
REAL               ,DIMENSION(D%NIJT,D%NKT)      ,INTENT(OUT)  :: PUMF    ! updraft mass flux (kg/s)
REAL               ,DIMENSION(D%NIJT,D%NKT)      ,INTENT(OUT)  :: PTHC    ! conv. adj. grid scale theta
REAL               ,DIMENSION(D%NIJT,D%NKT)      ,INTENT(OUT)  :: PRVC    ! conv. adj. grid scale r_w
REAL               ,DIMENSION(D%NIJT,D%NKT)      ,INTENT(OUT)  :: PRCC    ! conv. adj. grid scale r_c
REAL               ,DIMENSION(D%NIJT,D%NKT)      ,INTENT(OUT)  :: PRIC    ! conv. adj. grid scale r_i
INTEGER            ,DIMENSION(D%NIJT)            ,INTENT(OUT)  :: ICTL    ! index for cloud top level
INTEGER            ,DIMENSION(D%NIJT)            ,INTENT(OUT)  :: IMINCTL ! min between index for cloud top level
                                                        ! and lifting condensation level
REAL               ,DIMENSION(D%NIJT,D%NKT,KCH1) ,INTENT(OUT)  :: PPCH1TEN
!
!
REAL, DIMENSION(D%NIJT)             :: ZWORK2, ZWORK2B ! work array
REAL                               :: ZW1     ! work variable
INTEGER  :: JI                      ! horizontal loop index
INTEGER  :: JN                      ! number of tracers
INTEGER  :: JK, JKM, JKP            ! vertical loop index
INTEGER  :: IKB, IKE                ! vertical loop bounds
!
!
!*       0.2   Declarations of local allocatable  variables :
!
INTEGER, DIMENSION(D%NIJT)  :: IETL    ! index for zero buoyancy level
INTEGER, DIMENSION(D%NIJT)  :: ILFS    ! index for level of free sink
!
! grid scale variables
REAL, DIMENSION(D%NIJT,D%NKT)  :: ZDPRES  ! pressure difference between
                                              ! bottom and top of layer (Pa)
REAL, DIMENSION(D%NIJT,D%NKT)  :: ZTHL    ! grid scale enthalpy (J/kg)
REAL, DIMENSION(D%NIJT,D%NKT)  :: ZRW     ! grid scale total water (kg/kg)
!
! updraft variables
REAL, DIMENSION(D%NIJT,D%NKT)  :: ZUER    ! updraft entrainment (kg/s)
REAL, DIMENSION(D%NIJT,D%NKT)  :: ZUDR    ! updraft detrainment (kg/s)
REAL, DIMENSION(D%NIJT,D%NKT)  :: ZUTHL   ! updraft enthalpy (J/kg)
REAL, DIMENSION(D%NIJT,D%NKT)  :: ZUTHV   ! updraft theta_v (K)
REAL, DIMENSION(D%NIJT,D%NKT)  :: ZURW    ! updraft total water (kg/kg)
REAL, DIMENSION(D%NIJT,D%NKT)  :: ZURC    ! updraft cloud water (kg/kg)
REAL, DIMENSION(D%NIJT,D%NKT)  :: ZURI    ! updraft cloud ice   (kg/kg)
REAL, DIMENSION(D%NIJT)       :: ZCAPE   ! available potent. energy
!
! downdraft variables
REAL, DIMENSION(D%NIJT,D%NKT)  :: ZDMF    ! downdraft mass flux (kg/s)
REAL, DIMENSION(D%NIJT,D%NKT)  :: ZDER    ! downdraft entrainment (kg/s)
REAL, DIMENSION(D%NIJT,D%NKT)  :: ZDDR    ! downdraft detrainment (kg/s)
!
! closure variables
REAL, DIMENSION(D%NIJT)       :: ZDXDY
REAL, DIMENSION(D%NIJT,D%NKT)  :: ZLMASS  ! mass of model layer (kg)
REAL, DIMENSION(D%NIJT)       :: ZTIMEC  ! advective time period
!
REAL, DIMENSION(D%NIJT,D%NKT)  :: ZWSUB   ! envir. compensating subsidence (Pa/s)
!
LOGICAL, DIMENSION(D%NIJT)    :: GTRIG2  ! logical mask for convection
REAL, DIMENSION(D%NIJT)       :: ZCPH    ! specific heat C_ph
REAL, DIMENSION(D%NIJT)       :: ZLV, ZLS! latent heat of vaporis., sublim.
!
! Chemical Tracers:
REAL, DIMENSION(D%NIJT,KCH1)     :: ZWORK3  ! conv. adjust. chemical specy 1
REAL, DIMENSION(D%NIJT,D%NKT,KCH1):: ZCH1C   ! conv. adjust. chemical specy 1
INTEGER                          :: IFTSTEPS ! only used for chemical tracers
REAL :: ZWK

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SHALLOW_CONVECTION_PART2',0,ZHOOK_HANDLE)
ZDPRES = 0.0
ZTHL  = 0.0
ZRW   = 0.0
IKB = 1 + CVPEXT%JCVEXB
IKE = D%NKT - CVPEXT%JCVEXT

DO JK = 1, IKB - 1
  PUMF (:,JK)    = 0.
  PTHC (:,JK)    = 0.
  PRVC (:,JK)    = 0.  
  PRCC (:,JK)    = 0.  
  PRIC (:,JK)    = 0.
  PPCH1TEN (:,JK,:) = 0.
ENDDO

DO JK = IKE + 1, D%NKT
  PUMF (:,JK)    = 0.
  PTHC (:,JK)    = 0.
  PRVC (:,JK)    = 0.  
  PRCC (:,JK)    = 0.  
  PRIC (:,JK)    = 0.
  PPCH1TEN (:,JK,:) = 0.
ENDDO

!
!*           3.2    Compute pressure difference
!                   ---------------------------------------------------
!
ZDPRES(:,IKB) = 0.
DO JK = IKB + 1, IKE
  ZDPRES(:,JK)  = PPABST(:,JK-1) - PPABST(:,JK)
END DO
!
!*           3.3   Compute environm. enthalpy and total water = r_v + r_i + r_c
!                  ----------------------------------------------------------
!
DO JK = IKB, IKE, 1
  ZRW(:,JK)  = MAX(0., PRVT(:,JK)) + MAX(0., PRCT(:,JK)) + MAX(0., PRIT(:,JK))
  ZCPH(:)    = CST%XCPD + CST%XCPV * ZRW(:,JK)
  ZLV(:)     = CST%XLVTT + ( CST%XCPV - CST%XCL ) * ( PTT(:,JK) - CST%XTT ) ! compute L_v
  ZLS(:)     = CST%XLSTT + ( CST%XCPV - CST%XCI ) * ( PTT(:,JK) - CST%XTT ) ! compute L_i
  ZTHL(:,JK) = ZCPH(:) * PTT(:,JK) + ( 1. + ZRW(:,JK) ) * CST%XG * PZZ(:,JK) &
               - ZLV(:) * MAX(0., PRCT(:,JK)) - ZLS(:) * MAX(0., PRIT(:,JK))
END DO
!
!-------------------------------------------------------------------------------
!
!*           4.     Compute updraft properties
!                   ----------------------------
!
!*           4.1    Set mass flux at LCL ( here a unit mass flux with w = 1 m/s )
!                   -------------------------------------------------------------
!
ZWK=CVP_SHAL%XA25 * 1.E-3
CALL CONVECT_UPDRAFT_SHAL(CVP_SHAL, CVPEXT, CST, D, CONVPAR, KICE, PPABST,      &
                          ZDPRES, PZZ, ZTHL, PSTHV, PSTHES, ZRW,       &
                          PSTHLCL, PSTLCL, PSRVLCL, PSWLCL, PSZLCL,    &
                          PSTHVELCL, ZWK, GTRIG2,    &
                          ISLCL, ISDPL, ISPBL, PUMF, ZUER, ZUDR, ZUTHL,&
                          ZUTHV, ZURW, ZURC, ZURI, ZCAPE, ICTL, IETL,  &
                          GTRIG1)

ZDMF(:,:) = 0.
ZDER(:,:) = 0.
ZDDR(:,:) = 0.
ILFS(:)   = IKB
DO JK = IKB, IKE
  ZLMASS(:,JK)  = CVP_SHAL%XA25 * ZDPRES(:,JK) / CST%XG  ! mass of model layer
END DO
ZLMASS(:,IKB) = ZLMASS(:,IKB+1)
!
!-------------------------------------------------------------------------------
!
!*           5.     Compute downdraft properties
!                   ----------------------------
!
  ZTIMEC(:) = CVP_SHAL%XCTIME_SHAL
  IF ( OSETTADJ ) ZTIMEC(:) = PTADJS
!
!*           7.     Determine adjusted environmental values assuming
!                   that all available buoyant energy must be removed
!                   within an advective time step ZTIMEC.
!                   ---------------------------------------------------
!
  CALL CONVECT_CLOSURE_SHAL(CVP_SHAL, CVPEXT, CST, D, PPABST, ZDPRES,  &
                            PZZ, ZLMASS, ZTHL, PTHT, ZRW, PRCT, PRIT,  &
                            GTRIG2, PTHC, PRVC, PRCC, PRIC, ZWSUB,     &
                            ISLCL, ISDPL, ISPBL, ICTL, PUMF, ZUER,     &
                            ZUDR, ZUTHL, ZURW, ZURC, ZURI, ZCAPE,      &
                            ZTIMEC, IFTSTEPS)
!
!-------------------------------------------------------------------------------
!
!*           8.     Determine the final grid-scale (environmental) convective
!                   tendencies and set convective counter
!                   --------------------------------------------------------
!
!
!*           8.1    Grid scale tendencies
!                   ---------------------
!
          ! in order to save memory, the tendencies are temporarily stored
          ! in the tables for the adjusted grid-scale values
!
DO JK = IKB, IKE
  DO JI = D%NIJB,D%NIJE
    PTHC(JI,JK) = ( PTHC(JI,JK) - PTHT(JI,JK) ) / ZTIMEC(JI)             &
      * ( PPABST(JI,JK) / CST%XP00 ) ** PRDOCP ! change theta in temperature
    PRVC(JI,JK) = ( PRVC(JI,JK) - ZRW(JI,JK) + MAX(0., PRCT(JI,JK)) + MAX(0., PRIT(JI,JK)) ) &
                                         / ZTIMEC(JI)

    PRCC(JI,JK) = ( PRCC(JI,JK) - MAX(0., PRCT(JI,JK)) ) / ZTIMEC(JI)
    PRIC(JI,JK) = ( PRIC(JI,JK) - MAX(0., PRIT(JI,JK)) ) / ZTIMEC(JI)
  ENDDO
END DO
!
!
!*           8.2    Apply conservation correction
!                   -----------------------------
!
          ! adjustment at cloud top to smooth possible discontinuous profiles at PBL inversions
          ! (+ - - tendencies for moisture )
!
!
IF (CVP_SHAL%LLSMOOTH) THEN
  DO JI = D%NIJB,D%NIJE
     JK = ICTL(JI)
     JKM= MAX(2,ICTL(JI)-1)
     JKP= MAX(2,ICTL(JI)-2)
     PRVC(JI,JKM) = PRVC(JI,JKM) + .5 * PRVC(JI,JK)
     PRCC(JI,JKM) = PRCC(JI,JKM) + .5 * PRCC(JI,JK)
     PRIC(JI,JKM) = PRIC(JI,JKM) + .5 * PRIC(JI,JK)
     PTHC(JI,JKM) = PTHC(JI,JKM) + .5 * PTHC(JI,JK)
     PRVC(JI,JKP) = PRVC(JI,JKP) + .3 * PRVC(JI,JK)
     PRCC(JI,JKP) = PRCC(JI,JKP) + .3 * PRCC(JI,JK)
     PRIC(JI,JKP) = PRIC(JI,JKP) + .3 * PRIC(JI,JK)
     PTHC(JI,JKP) = PTHC(JI,JKP) + .3 * PTHC(JI,JK)
     PRVC(JI,JK)  = .2 * PRVC(JI,JK)
     PRCC(JI,JK)  = .2 * PRCC(JI,JK)
     PRIC(JI,JK)  = .2 * PRIC(JI,JK)
     PTHC(JI,JK)  = .2 * PTHC(JI,JK)
  END DO
ENDIF
!
!
          ! Compute vertical integrals - Fluxes
!
JKM = IKE
ZWORK2(:) = 0.
ZWORK2B(:) = 0.
DO JK = IKB+1, JKM
  JKP = JK + 1
  DO JI = D%NIJB,D%NIJE
    IF ( JK <= ICTL(JI) ) THEN
    ZW1 =  PRVC(JI,JK) + PRCC(JI,JK) + PRIC(JI,JK)
    ZWORK2(JI) = ZWORK2(JI) +  ZW1 *          & ! moisture
                                .5 * (PPABST(JI,JK-1) - PPABST(JI,JKP)) / CST%XG
    ZW1 = ( CST%XCPD + CST%XCPV * ZRW(JI,JK) )* PTHC(JI,JK)   - &
          ( CST%XLVTT + ( CST%XCPV - CST%XCL ) * ( PTT(JI,JK) - CST%XTT ) ) * PRCC(JI,JK) - &
          ( CST%XLSTT + ( CST%XCPV - CST%XCL ) * ( PTT(JI,JK) - CST%XTT ) ) * PRIC(JI,JK)
    ZWORK2B(JI) = ZWORK2B(JI) + ZW1 *         & ! energy
                                .5 * (PPABST(JI,JK-1) - PPABST(JI,JKP)) / CST%XG
    END IF
  END DO
END DO
!
          ! Budget error (integral must be zero)
!
DO JI = D%NIJB,D%NIJE
  IF ( ICTL(JI) > IKB+1 ) THEN
    JKP = ICTL(JI)
    ZW1 = CST%XG / ( PPABST(JI,IKB) - PPABST(JI,JKP) - &
              .5 * (ZDPRES(JI,IKB+1) - ZDPRES(JI,JKP+1)) )
    ZWORK2(JI) =  ZWORK2(JI) * ZW1
    ZWORK2B(JI) = ZWORK2B(JI)* ZW1
  END IF
END DO
!
          ! Apply uniform correction
!
DO JK = JKM, IKB+1, -1
  DO JI = D%NIJB,D%NIJE
    IF ( ICTL(JI) > IKB+1 .AND. JK <= ICTL(JI) ) THEN
      PRVC(JI,JK) = PRVC(JI,JK) - ZWORK2(JI)                                ! moisture
      PTHC(JI,JK) = PTHC(JI,JK) - ZWORK2B(JI) /  CST%XCPD                       ! enthalpy
    END IF
  END DO
END DO
!
!*           8.7    Compute convective tendencies for Tracers
!                   ------------------------------------------
!
IF ( OCH1CONV ) THEN
  ZDXDY(:)=CVP_SHAL%XA25
  CALL CONVECT_CHEM_TRANSPORT(CVPEXT, D, NSV, CST, KCH1, PCH1, ZCH1C, ISDPL,&
                              ISPBL, ISLCL, ICTL, ILFS, ILFS, PUMF,    &
                              ZUER, ZUDR, ZDMF, ZDER, ZDDR, ZTIMEC,    &
                              ZDXDY, ZDMF(:,1), ZLMASS, ZWSUB, &
                              IFTSTEPS)
!
!
!*           8.8    Apply conservation correction
!                   -----------------------------
!
          ! Compute vertical integrals
!
  JKM = IKE
  DO JN = 1, KCH1
    IF(JN < NSV%NSV_LGBEG .OR. JN>NSV%NSV_LGEND-1) THEN ! no correction for xy lagrangian variables
      ZWORK3(:,JN) = 0.
      ZWORK2(:)    = 0.
      DO JK = IKB+1, JKM
        JKP = JK + 1
        DO JI = D%NIJB,D%NIJE
          ZW1 = .5 * (PPABST(JI,JK-1) - PPABST(JI,JKP))
          ZWORK3(JI,JN) = ZWORK3(JI,JN) + (ZCH1C(JI,JK,JN)-PCH1(JI,JK,JN)) * ZW1
          ZWORK2(JI)    = ZWORK2(JI)    + ABS(ZCH1C(JI,JK,JN)) * ZW1
        END DO
      END DO
      !
      ! Apply concentration weighted correction
      !
      DO JK = JKM, IKB+1, -1
        DO JI = D%NIJB,D%NIJE
          IF ( ICTL(JI) > IKB+1 .AND. JK <= ICTL(JI) ) THEN
            ZCH1C(JI,JK,JN) = ZCH1C(JI,JK,JN) -   &
                              ZWORK3(JI,JN)*ABS(ZCH1C(JI,JK,JN))/MAX(1.E-30,ZWORK2(JI))
          END IF
#ifndef PHYEX_MESONH
          PPCH1TEN(JI,JK,JN) = (ZCH1C(JI,JK,JN)-PCH1(JI,JK,JN) ) / ZTIMEC(JI)
          IF(.NOT. GTRIG1(JI)) PPCH1TEN(JI,JK,JN) = 0.
#endif
        END DO
      END DO
    END IF
    !
#ifdef PHYEX_MESONH
    DO JK = IKB, IKE
      DO JI = D%NIJB,D%NIJE
        PPCH1TEN(JI,JK,JN) = (ZCH1C(JI,JK,JN)-PCH1(JI,JK,JN) ) / ZTIMEC(JI)
        IF(.NOT. GTRIG1(JI)) PPCH1TEN(JI,JK,JN) = 0.
      ENDDO
    ENDDO
#endif
  END DO
END IF

DO JK = IKB, IKE
  DO JI=D%NIJB, D%NIJE
    IF (ICTL(JI) <= IKB+1) THEN
      PUMF(JI,JK) = 0.
    ELSE
      PUMF(JI,JK)  = PUMF(JI,JK) / CVP_SHAL%XA25 ! Mass flux per unit area
    ENDIF
  ENDDO
END DO

DO JI=D%NIJB, D%NIJE
  IMINCTL(JI) = MIN(ISLCL(JI), ICTL(JI))
ENDDO

DO JK = IKB, IKE
  DO JI = D%NIJB,D%NIJE
    IF(.NOT. GTRIG1(JI))THEN
      PTHC(JI, JK) = 0.
      PRVC(JI, JK) = 0.
      PRCC(JI, JK) = 0.
      PRIC(JI, JK) = 0.
    ENDIF
  ENDDO
ENDDO
DO JI = D%NIJB,D%NIJE
  IF(.NOT. GTRIG1(JI))THEN
    ICTL(JI) = 0.
    IMINCTL(JI) = 0.
  ENDIF
ENDDO

! Apparently, this level is left undefined 

PUMF (:,D%NKT) = 0.    
PTHC (:,D%NKT) = 0.    
PRVC (:,D%NKT) = 0.    
PRCC (:,D%NKT) = 0.    
PRIC (:,D%NKT) = 0.    
PPCH1TEN (:,D%NKT,:) = 0.

IF (LHOOK) CALL DR_HOOK('SHALLOW_CONVECTION_PART2',1,ZHOOK_HANDLE)
END SUBROUTINE SHALLOW_CONVECTION_PART2

