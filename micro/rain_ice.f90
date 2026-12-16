MODULE MODI_RAIN_ICE
INTERFACE
SUBROUTINE RAIN_ICE ( D, CST, PARAMI, ICEP, ICED, ELECP, ELECD, BUCONF, LIMAP,&
 LIMAC, LIMAM, OELEC, OSEDIM_BEARD, PTHVREFZIKB, PTSTEP, KRR, PEXN, PDZZ,&
 PRHODJ, PRHODREF, PEXNREF, PPABST, PCIT, PCLDFR,PICLDFR, PSSIO, PSSIU, PIFR,&
 PHLC_HRC, PHLC_HCF, PHLI_HRI, PHLI_HCF, PTHT, PRT, PTHS, PRS, PINPRC, PINPRR,&
 PEVAP3D, PINPRS, PINPRG, PINDEP, PRAINFR, PSIGS, TBUDGETS, KBUDGETS, PQPIT,&
 PQCT, PQRT, PQIT, PQST, PQGT, PQNIT, PQPIS, PQCS, PQRS, PQIS, PQSS, PQGS,&
 PQNIS, PEFIELDW, PLATHAM_IAGGS, PSEA, PTOWN, PCONC3D, PINPRH, PFPR, PQHT, PQHS&
, PICENU, PRCRIAUTI, PRCRIAUTC )

USE MODD_DIMPHYEX, ONLY: DIMPHYEX_T
USE MODD_BUDGET, ONLY: TBUDGETDATA_PTR, TBUDGETCONF_T
USE MODD_CST, ONLY: CST_T
USE MODD_PARAM_ICE_N, ONLY: PARAM_ICE_T
USE MODD_RAIN_ICE_DESCR_N, ONLY: RAIN_ICE_DESCR_T
USE MODD_RAIN_ICE_PARAM_N, ONLY: RAIN_ICE_PARAM_T
USE MODD_ELEC_PARAM, ONLY: ELEC_PARAM_T
USE MODD_ELEC_DESCR, ONLY: ELEC_DESCR_T

USE MODD_PARAM_LIMA_MIXED, ONLY: PARAM_LIMA_MIXED_T
USE MODD_PARAM_LIMA_COLD, ONLY: PARAM_LIMA_COLD_T
USE MODD_PARAM_LIMA, ONLY: PARAM_LIMA_T
IMPLICIT NONE
TYPE(DIMPHYEX_T), INTENT(IN) :: D
TYPE(CST_T), INTENT(IN) :: CST
TYPE(PARAM_ICE_T), INTENT(IN) :: PARAMI
TYPE(RAIN_ICE_PARAM_T), INTENT(IN) :: ICEP
TYPE(RAIN_ICE_DESCR_T), INTENT(IN) :: ICED
TYPE(ELEC_PARAM_T), INTENT(IN) :: ELECP
TYPE(ELEC_DESCR_T), INTENT(IN) :: ELECD
TYPE(TBUDGETCONF_T), INTENT(IN) :: BUCONF
TYPE(PARAM_LIMA_T),INTENT(IN)::LIMAP
TYPE(PARAM_LIMA_COLD_T),INTENT(IN)::LIMAC
TYPE(PARAM_LIMA_MIXED_T),INTENT(IN)::LIMAM
LOGICAL, INTENT(IN) :: OELEC
LOGICAL, INTENT(IN) :: OSEDIM_BEARD
REAL, INTENT(IN) :: PTHVREFZIKB
REAL, INTENT(IN) :: PTSTEP
INTEGER, INTENT(IN) :: KRR
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PEXN
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PDZZ
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PRHODJ
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PRHODREF
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PEXNREF
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PPABST
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) :: PCIT
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PCLDFR
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PICLDFR
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PSSIO
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PSSIU
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PIFR

REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) :: PHLC_HRC
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) :: PHLC_HCF
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) :: PHLI_HRI
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) :: PHLI_HCF
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PTHT
REAL, DIMENSION(D%NIJT,D%NKT,KRR), INTENT(IN) :: PRT
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(INOUT) :: PTHS
REAL, DIMENSION(D%NIJT,D%NKT,KRR), INTENT(INOUT) :: PRS
REAL, DIMENSION(D%NIJT), INTENT(OUT) :: PINPRC
REAL, DIMENSION(D%NIJT), INTENT(OUT) :: PINPRR
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT) :: PEVAP3D
REAL, DIMENSION(D%NIJT), INTENT(OUT) :: PINPRS
REAL, DIMENSION(D%NIJT), INTENT(OUT) :: PINPRG
REAL, DIMENSION(D%NIJT), INTENT(OUT) :: PINDEP
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT) :: PRAINFR
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(IN) :: PSIGS
TYPE(TBUDGETDATA_PTR), DIMENSION(KBUDGETS), INTENT(INOUT) :: TBUDGETS
INTEGER, INTENT(IN) :: KBUDGETS
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL,&
 INTENT(IN) :: PQPIT
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL,&
 INTENT(INOUT) :: PQCT
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL,&
 INTENT(INOUT) :: PQRT
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL,&
 INTENT(INOUT) :: PQIT
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL,&
 INTENT(INOUT) :: PQST
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL,&
 INTENT(INOUT) :: PQGT
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL,&
 INTENT(IN) :: PQNIT
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL,&
 INTENT(INOUT) :: PQPIS
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL,&
 INTENT(INOUT) :: PQCS
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL,&
 INTENT(INOUT) :: PQRS
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL,&
 INTENT(INOUT) :: PQIS
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL,&
 INTENT(INOUT) :: PQSS
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL,&
 INTENT(INOUT) :: PQGS
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL,&
 INTENT(INOUT) :: PQNIS
REAL, DIMENSION(MERGE(D%NIJT,0,OSEDIM_BEARD),MERGE(D%NKT,0,OSEDIM_BEARD)),&
 OPTIONAL, INTENT(IN) :: PEFIELDW
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL,&
 INTENT(IN) :: PLATHAM_IAGGS
REAL, DIMENSION(D%NIJT), OPTIONAL, INTENT(IN) :: PSEA
REAL, DIMENSION(D%NIJT), OPTIONAL, INTENT(IN) :: PTOWN
REAL, DIMENSION(D%NIJT,D%NKT), OPTIONAL, INTENT(IN) :: PCONC3D
REAL, DIMENSION(D%NIJT), OPTIONAL, INTENT(OUT) :: PINPRH
REAL, DIMENSION(D%NIJT,D%NKT,KRR), OPTIONAL, INTENT(OUT) :: PFPR
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL,&
 INTENT(INOUT) :: PQHT
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL,&
 INTENT(INOUT) :: PQHS
REAL, DIMENSION(D%NIJT,D%NKT), OPTIONAL, INTENT(IN) :: PICENU
REAL, DIMENSION(D%NIJT,D%NKT), OPTIONAL, INTENT(IN) :: PRCRIAUTI
REAL, DIMENSION(D%NIJT,D%NKT), OPTIONAL, INTENT(IN) :: PRCRIAUTC
END SUBROUTINE RAIN_ICE
END INTERFACE
END MODULE MODI_RAIN_ICE
!MNH_LIC Copyright 1995-2025 CNRS, Meteo-France and Universite Paul Sabatier
!MNH_LIC This is part of the Meso-NH software governed by the CeCILL-C licence
!MNH_LIC version 1. See LICENSE, CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt
!MNH_LIC for details. version 1.
!-----------------------------------------------------------------
!     ######spl
       SUBROUTINE RAIN_ICE ( D, CST, PARAMI, ICEP, ICED, ELECP, ELECD, BUCONF,     &
                             LIMAP, LIMAC, LIMAM, &
                             OELEC, OSEDIM_BEARD, PTHVREFZIKB,                     &
                             PTSTEP, KRR, PEXN,                                    &
                             PDZZ, PRHODJ, PRHODREF, PEXNREF, PPABST, PCIT, PCLDFR,&
                             PICLDFR, PSSIO, PSSIU, PIFR,                 &
                             PHLC_HRC, PHLC_HCF, PHLI_HRI, PHLI_HCF,               &
                             PTHT, PRT, PTHS, PRS, &
                             PINPRC, PINPRR, PEVAP3D,                              &
                             PINPRS, PINPRG, PINDEP, PRAINFR, PSIGS,               &
                             TBUDGETS, KBUDGETS,                                   &
                             PQPIT, PQCT, PQRT, PQIT, PQST, PQGT, PQNIT,           &
                             PQPIS, PQCS, PQRS, PQIS, PQSS, PQGS, PQNIS,           &
                             PEFIELDW, PLATHAM_IAGGS,                              &
                             PSEA, PTOWN, PCONC3D,                                 &
                             PINPRH, PFPR, PQHT, PQHS,                             &
                             PICENU, PRCRIAUTI, PRCRIAUTC        )
!     #############################################################################
!
!!****  * -  compute the explicit microphysical sources
!!
!!    PURPOSE
!!    -------
!!      The purpose of this routine is to compute the slow microphysical sources
!!    which can be computed explicitly
!!
!!
!!**  METHOD
!!    ------
!!      The autoconversion computation follows Kessler (1969).
!!      The sedimentation rate is computed with a time spliting technique and
!!    an upstream scheme, written as a difference of non-advective fluxes. This
!!    source term is added to the future instant ( split-implicit process ).
!!      The others microphysical processes are evaluated at the central instant
!!    (split-explicit process ): autoconversion, accretion and rain evaporation.
!!      These last 3 terms are bounded in order not to create negative values
!!    for the water species at the future instant.
!!
!!    EXTERNAL
!!    --------
!!      None
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!      Module MODD_CST
!!          XP00               ! Reference pressure
!!          XRD,XRV            ! Gaz  constant for dry air, vapor
!!          XMD,XMV            ! Molecular weight for dry air, vapor
!!          XCPD               ! Cpd (dry air)
!!          XCL                ! Cl (liquid)
!!          XCI                ! Ci (solid)
!!          XTT                ! Triple point temperature
!!          XLVTT              ! Vaporization heat constant
!!          XALPW,XBETAW,XGAMW ! Constants for saturation vapor pressure
!!                               function over liquid water
!!          XALPI,XBETAI,XGAMI ! Constants for saturation vapor pressure
!!                               function over solid ice
!!
!!    REFERENCE
!!    ---------
!!
!!      Book1 and Book2 of documentation ( routine RAIN_ICE )
!!
!!    AUTHOR
!!    ------
!!      J.-P. Pinty      * Laboratoire d'Aerologie*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    02/11/95
!!      (J.Viviand) 04/02/97  debug accumulated prcipitation & convert
!!                            precipitation rate in m/s
!!      (J.-P. Pinty) 17/02/97  add budget calls
!!      (J.-P. Pinty) 17/11/97  set ice sedim. for cirrus ice, reset RCHONI
!!                              and RRHONG, reverse order for DEALLOCATE
!!      (J.-P. Pinty) 11/02/98  correction of the air dynamical viscosity and
!!                              add advance of the budget calls
!!      (J.-P. Pinty) 18/05/98  correction of the air density in the RIAUTS
!!                              process
!!      (J.-P. Pinty) 18/11/98  split the main routine
!!      (V. Masson)   18/11/98  bug in IVEC1 and IVEC2 upper limits
!!      (J. Escobar & J.-P. Pinty)
!!                    11/12/98  contains and rewrite count+pack
!!      (J. Stein & J.-P. Pinty)
!!                    14/10/99  correction for very small RIT
!!      (J. Escobar & J.-P. Pinty)
!!                    24/07/00  correction for very samll m.r. in
!!                              the sedimentation subroutine
!!      (M. Tomasini) 11/05/01  Autoconversion of rc into rr modification to take
!!                              into account the subgrid variance
!!                              (cf Redelsperger & Sommeria JAS 86)
!!      (G. Molinie)  21/05/99  bug in RRCFRIG process, RHODREF**(-1) missing
!!                              in RSRIMCG
!!      (G. Molinie & J.-P. Pinty)
!!                    21/06/99  bug in RACCS process
!!      (P. Jabouille) 27/05/04 safety test for case where esw/i(T)> pabs (~Z>40km)
!!      (J-.P. Chaboureau) 12/02/05  temperature depending ice-to-snow autocon-
!!                              version threshold (Chaboureau and Pinty GRL 2006)
!!      (J.-P. Pinty) 01/01/O1  add the hail category and correction of the
!!                              wet growth rate of the graupeln
!!      (S.Remy & C.Lac) 06/06 Add the cloud sedimentation
!!      (S.Remy & C.Lac) 06/06 Sedimentation becoming the last process
!!      to settle the precipitating species created during the current time step
!!      (S.Remy & C.Lac) 06/06 Modification of the algorithm of sedimentation
!!      to settle n times the precipitating species created during Dt/n instead
!!      of Dt
!!      (C.Lac) 11/06 Optimization of the sedimentation loop for NEC
!!      (J.Escobar) 18/01/2008 Parallel Bug in Budget when IMICRO >= 1
!!                  --> Path inhibit this test by IMICRO >= 0 allway true
!!      (Y.Seity) 03/2008 Add Statistic sedimentation
!!      (Y.Seity) 10/2009 Added condition for the raindrop accretion of the aggregates
!!         into graupeln process (5.2.6) to avoid negative graupel mixing ratio
!!      (V.Masson, C.Lac) 09/2010 Correction in split sedimentation for
!!                                reproducibility
!!      (S. Riette) Oct 2010 Better vectorisation of RAIN_ICE_SEDIMENTATION_STAT
!!      (Y. Seity), 02-2012  add possibility to run with reversed vertical levels
!!      (L. Bengtsson), 02-2013 Passing in land/sea mask and town fraction in
!!                      order to use different cloud droplet number conc. over
!!                      land, sea and urban areas in the cloud sedimentation.
!!      (D. Degrauwe), 2013-11: Export upper-air precipitation fluxes PFPR.
!!      (S. Riette) Nov 2013 Protection against null sigma
!!      (C. Lac) FIT temporal scheme : instant M removed
!!      (JP Pinty), 01-2014 : ICE4 : partial reconversion of hail to graupel
!!              July, 2015 (O.Nuissier/F.Duffourg) Add microphysics diagnostic for
!!                                      aircraft, ballon and profiler
!!      J.Escobar : 15/09/2015 : WENO5 & JPHEXT <> 1
!!      C.Lac : 10/2016 : add droplet deposition
!!      C.Lac : 01/2017 : correction on droplet deposition
!!      J.Escobar : 10/2017 : for real*4 , limit exp() in RAIN_ICE_SLOW with XMNH_HUGE_12_LOG
!!      (C. Abiven, Y. Léauté, V. Seigner, S. Riette) Phasing of Turner rain subgrid param
!!      (S. Riette) Source code split into several files
!!                  02/2019 C.Lac add rain fraction as an output field
!!  P. Wautelet 10/04/2019: replace ABORT and STOP calls by Print_msg
!!  P. Wautelet 28/05/2019: move COUNTJV function to tools.f90
!!  P. Wautelet 29/05/2019: remove PACK/UNPACK intrinsics (to get more performance and better OpenACC support)
!!  P. Wautelet 17/01/2020: move Quicksort to tools.f90
!!  P. Wautelet    02/2020: use the new data structures and subroutines for budgets
!!  P. Wautelet 25/02/2020: bugfix: add missing budget: WETH_BU_RRG
!!     R. El Khatib 24-Aug-2021 Optimizations
!  J. Wurtz       03/2022: New snow characteristics with LSNOW_T
!  C. Barthe      03/2023: Add call to cloud electrification
!  C. Barthe      06/2023: Add retroaction of electric field on IAGGS
!  C. Barthe      07/2023: use new data structures for electricity
!! S. Riette Sept 23: e from ice4_tendencies
!-----------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE YOMHOOK , ONLY : LHOOK, DR_HOOK, JPHOOK

USE MODD_DIMPHYEX,   ONLY: DIMPHYEX_t
USE MODD_BUDGET,         ONLY: TBUDGETDATA_PTR, TBUDGETCONF_t
USE MODD_CST,            ONLY: CST_t
USE MODD_PARAM_ICE_n,      ONLY: PARAM_ICE_t
USE MODD_RAIN_ICE_DESCR_n, ONLY: RAIN_ICE_DESCR_t
USE MODD_RAIN_ICE_PARAM_n, ONLY: RAIN_ICE_PARAM_t
USE MODD_ELEC_PARAM,     ONLY: ELEC_PARAM_t
USE MODD_ELEC_DESCR,     ONLY: ELEC_DESCR_t
USE MODD_FIELDS_ADDRESS, ONLY: IBUNUM, IBUNUM_EXTRA
USE MODE_MSG,            ONLY: PRINT_MSG
USE MODD_IO,             ONLY: NVERB_FATAL

USE MODI_RAIN_ICE_PART1, ONLY: RAIN_ICE_PART1
USE MODI_ICE4_PACK     , ONLY: ICE4_PACK
USE MODI_RAIN_ICE_PART3, ONLY: RAIN_ICE_PART3
!
USE MODD_PARAM_LIMA_MIXED,ONLY:PARAM_LIMA_MIXED_T
USE MODD_PARAM_LIMA_COLD, ONLY:PARAM_LIMA_COLD_T
USE MODD_PARAM_LIMA,      ONLY:PARAM_LIMA_T
!
IMPLICIT NONE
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
TYPE(ELEC_PARAM_t),       INTENT(IN)    :: ELECP   ! electrical parameters
TYPE(ELEC_DESCR_t),       INTENT(IN)    :: ELECD   ! electrical descriptive csts
TYPE(TBUDGETCONF_t),      INTENT(IN)    :: BUCONF
TYPE(PARAM_LIMA_T),INTENT(IN)::LIMAP
TYPE(PARAM_LIMA_COLD_T),INTENT(IN)::LIMAC
TYPE(PARAM_LIMA_MIXED_T),INTENT(IN)::LIMAM
LOGICAL,                  INTENT(IN)    :: OELEC  ! Switch for cloud electricity
LOGICAL,                  INTENT(IN)    :: OSEDIM_BEARD  ! Switch for effect of electrical forces on sedim.
REAL,                     INTENT(IN)    :: PTHVREFZIKB ! Reference thv at IKB for electricity
REAL,                     INTENT(IN)    :: PTSTEP  ! Double Time step (single if cold start)
INTEGER,                  INTENT(IN)    :: KRR     ! Number of moist variable
!
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    :: PEXN    ! Exner function
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    :: PDZZ    ! Layer thikness (m)
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    :: PRHODJ  ! Dry density * Jacobian
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    :: PRHODREF! Reference density
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    :: PEXNREF ! Reference Exner function
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    :: PPABST  ! absolute pressure at t
!
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(INOUT) :: PCIT    ! Pristine ice n.c. at t
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    :: PCLDFR  ! Cloud fraction
! OCND2
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    :: PICLDFR ! Ice cloud fraction
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    :: PSSIO   ! Super-saturation with respect to ice in the supersaturated fraction
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    :: PSSIU   ! Sub-saturation with respect to ice in the  subsaturated fraction 
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    :: PIFR    ! Ratio cloud ice moist part to dry part 

REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(INOUT) :: PHLC_HRC
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(INOUT) :: PHLC_HCF
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(INOUT) :: PHLI_HRI
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(INOUT) :: PHLI_HCF
!
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    :: PTHT    ! Theta at time t
REAL, DIMENSION(D%NIJT,D%NKT,KRR),   INTENT(IN)    :: PRT    ! m.r. at t
!
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(INOUT) :: PTHS    ! Theta source
REAL, DIMENSION(D%NIJT,D%NKT,KRR),   INTENT(INOUT) :: PRS    ! m.r. source
!
REAL, DIMENSION(D%NIJT), INTENT(OUT)       :: PINPRC! Cloud instant precip
REAL, DIMENSION(D%NIJT), INTENT(OUT)       :: PINPRR! Rain instant precip
REAL, DIMENSION(D%NIJT,D%NKT), INTENT(OUT)     :: PEVAP3D! Rain evap profile
REAL, DIMENSION(D%NIJT), INTENT(OUT)       :: PINPRS! Snow instant precip
REAL, DIMENSION(D%NIJT), INTENT(OUT)       :: PINPRG! Graupel instant precip
REAL, DIMENSION(D%NIJT), INTENT(OUT) :: PINDEP  ! Cloud instant deposition
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(OUT) :: PRAINFR !Precipitation fraction
REAL, DIMENSION(D%NIJT,D%NKT),   INTENT(IN)    :: PSIGS   ! Sigma_s at t
!
TYPE(TBUDGETDATA_PTR), DIMENSION(KBUDGETS), INTENT(INOUT) :: TBUDGETS
INTEGER, INTENT(IN) :: KBUDGETS
!
! scalar variables for cloud electricity
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL, INTENT(IN)    :: PQPIT  ! Positive ion  -
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL, INTENT(INOUT) :: PQCT   ! Cloud droplet | 
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL, INTENT(INOUT) :: PQRT   ! Rain          | electric
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL, INTENT(INOUT) :: PQIT   ! Ice crystals  |  charge 
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL, INTENT(INOUT) :: PQST   ! Snow          |   at t
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL, INTENT(INOUT) :: PQGT   ! Graupel       |
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL, INTENT(IN)    :: PQNIT  ! Negative ion  -
!
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL, INTENT(INOUT) :: PQPIS  ! Positive ion  -
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL, INTENT(INOUT) :: PQCS   ! Cloud droplet | 
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL, INTENT(INOUT) :: PQRS   ! Rain          | electric
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL, INTENT(INOUT) :: PQIS   ! Ice crystals  |  charge 
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL, INTENT(INOUT) :: PQSS   ! Snow          |  source
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL, INTENT(INOUT) :: PQGS   ! Graupel       |
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL, INTENT(INOUT) :: PQNIS  ! Negative ion  -
!
REAL, DIMENSION(MERGE(D%NIJT,0,OSEDIM_BEARD),MERGE(D%NKT,0,OSEDIM_BEARD)), OPTIONAL, INTENT(IN) :: PEFIELDW ! vertical elec. field
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL, INTENT(IN)    :: PLATHAM_IAGGS ! E Function to simulate
                                                                                            ! enhancement of IAGGS
!
! optional variables
REAL, DIMENSION(D%NIJT),           OPTIONAL, INTENT(IN)    :: PSEA    ! Sea Mask
REAL, DIMENSION(D%NIJT),           OPTIONAL, INTENT(IN)    :: PTOWN   ! Fraction that is town
REAL, DIMENSION(D%NIJT,D%NKT), OPTIONAL,  INTENT(IN)    :: PCONC3D    ! Cloud droplet number concentration
REAL, DIMENSION(D%NIJT),           OPTIONAL, INTENT(OUT)   :: PINPRH  ! Hail instant precip
REAL, DIMENSION(D%NIJT,D%NKT,KRR), OPTIONAL, INTENT(OUT)   :: PFPR    ! upper-air precipitation fluxes
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL, INTENT(INOUT) :: PQHT ! Hail electric charge at t
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC),MERGE(D%NKT,0,OELEC)), OPTIONAL, INTENT(INOUT) :: PQHS ! Hail electric charge source
!
REAL, DIMENSION(D%NIJT,D%NKT), OPTIONAL, INTENT(IN)  :: PICENU
REAL, DIMENSION(D%NIJT,D%NKT), OPTIONAL, INTENT(IN)  :: PRCRIAUTI
REAL, DIMENSION(D%NIJT,D%NKT), OPTIONAL, INTENT(IN)  :: PRCRIAUTC
!
!*       0.2   Local variable declarations
!
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE
!
REAL, DIMENSION(D%NIJT,D%NKT) :: ZT
REAL, DIMENSION(D%NIJT,D%NKT) :: ZZ_LVFACT
REAL, DIMENSION(D%NIJT,D%NKT) :: ZZ_LSFACT
REAL, DIMENSION(D%NIJT,D%NKT,7) :: ZWR
REAL, DIMENSION(D%NIJT,D%NKT) :: ZWTH
REAL, DIMENSION(D%NIJT,D%NKT) :: ZCONC3D
LOGICAL, DIMENSION(D%NIJT,D%NKT) :: LLMICRO
REAL, DIMENSION(D%NIJT,D%NKT) :: ZZ_RVHENI
REAL, DIMENSION(D%NIJT,D%NKT) :: ZZZZ
REAL, DIMENSION(MERGE(D%NIJT,0,OELEC .OR. BUCONF%LBU_ENABLE), &
                MERGE(D%NKT,0,OELEC .OR. BUCONF%LBU_ENABLE), &
                MERGE(IBUNUM-IBUNUM_EXTRA,0,OELEC .OR. BUCONF%LBU_ENABLE)) :: &
           ZBUDGETS
REAL, DIMENSION(D%NIJT,D%NKT) :: ZRCRIAUTI, ZRCRIAUTC, ZICENU ! SPP perturbations (default values if not activated)
INTEGER :: IIJB, IIJE, IKT, JIJ, JK
!
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RAIN_ICE', 0, ZHOOK_HANDLE)
!
IIJB=D%NIJB
IIJE=D%NIJE
IKT=D%NKT
!
! The perturbed fields must be present when the perturbations are activated
IF (PARAMI%LPERT_ICENU .AND. .NOT. PRESENT(PICENU)) THEN
  CALL PRINT_MSG(NVERB_FATAL, 'GEN', 'RAIN_ICE', 'WITH LPERT_ICENU=TRUE PICENU MUST BE PRESENT IN RAIN_ICE')
END IF
IF (PARAMI%LPERT_RCRIAUTI .AND. .NOT. PRESENT(PRCRIAUTI)) THEN
  CALL PRINT_MSG(NVERB_FATAL, 'GEN', 'RAIN_ICE', 'WITH LPERT_RCRIAUTI=TRUE PRCRIAUTI MUST BE PRESENT IN RAIN_ICE')
END IF
IF (PARAMI%LPERT_RCRIAUTC .AND. .NOT. PRESENT(PRCRIAUTC)) THEN
  CALL PRINT_MSG(NVERB_FATAL, 'GEN', 'RAIN_ICE', 'WITH LPERT_RCRIAUTC=TRUE PRCRIAUTC MUST BE PRESENT IN RAIN_ICE')
END IF
!
! Arrays needed by the electricity, the sedimentation with electric field and the hail
IF (OELEC) THEN
  IF (.NOT. PRESENT(PLATHAM_IAGGS)) THEN
    CALL PRINT_MSG(NVERB_FATAL, 'GEN', 'RAIN_ICE', 'WITH OELEC=TRUE PLATHAM_IAGGS MUST BE PRESENT IN RAIN_ICE')
  END IF
  IF (.NOT. (PRESENT(PQPIT) .AND. PRESENT(PQCT) .AND. PRESENT(PQRT) .AND. PRESENT(PQIT) .AND. &
           & PRESENT(PQST) .AND. PRESENT(PQGT) .AND. PRESENT(PQNIT) .AND. &
           & PRESENT(PQPIS) .AND. PRESENT(PQCS) .AND. PRESENT(PQRS) .AND. PRESENT(PQIS) .AND. &
           & PRESENT(PQSS) .AND. PRESENT(PQGS) .AND. PRESENT(PQNIS))) THEN
    CALL PRINT_MSG(NVERB_FATAL, 'GEN', 'RAIN_ICE', &
                  &'WITH OELEC=TRUE THE ELECTRIC CHARGE ARRAYS PQ*T AND PQ*S MUST BE PRESENT IN RAIN_ICE')
  END IF
  IF (KRR==7 .AND. .NOT. (PRESENT(PQHT) .AND. PRESENT(PQHS))) THEN
    CALL PRINT_MSG(NVERB_FATAL, 'GEN', 'RAIN_ICE', 'WITH OELEC=TRUE AND KRR=7 PQHT AND PQHS MUST BE PRESENT IN RAIN_ICE')
  END IF
  IF (OSEDIM_BEARD .AND. .NOT. PRESENT(PEFIELDW)) THEN
    CALL PRINT_MSG(NVERB_FATAL, 'GEN', 'RAIN_ICE', 'WITH OELEC=TRUE AND OSEDIM_BEARD=TRUE PEFIELDW MUST BE PRESENT IN RAIN_ICE')
  END IF
END IF
IF (KRR==7 .AND. .NOT. PRESENT(PINPRH)) THEN
  CALL PRINT_MSG(NVERB_FATAL, 'GEN', 'RAIN_ICE', 'WITH KRR=7 PINPRH MUST BE PRESENT IN RAIN_ICE')
END IF
!
! SPP perturbations (default values if not activated)
IF (PARAMI%LPERT_RCRIAUTI) THEN
!$acc kernels
  !$mnh_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
  ZRCRIAUTI(:,:) = PRCRIAUTI(:,:)
  !$mnh_end_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
!$acc end kernels
ELSE
!$acc kernels
  ZRCRIAUTI(:,:) = ICEP%XCRIAUTI
!$acc end kernels
ENDIF
IF (PARAMI%LPERT_RCRIAUTC) THEN
!$acc kernels
  !$mnh_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
  ZRCRIAUTC(:,:) = PRCRIAUTC(:,:)
  !$mnh_end_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
!$acc end kernels
ELSE
!$acc kernels
  ZRCRIAUTC(:,:) = ICEP%XCRIAUTC
!$acc end kernels
ENDIF
IF (PARAMI%LPERT_ICENU) THEN
!$acc kernels
  !$mnh_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
  ZICENU(:,:) = PICENU(:,:)
  !$mnh_end_expand_array(JIJ=IIJB:IIJE,JK=1:IKT)
!$acc end kernels
ELSE
!$acc kernels
  ZICENU(:,:) = 1.
!$acc end kernels
ENDIF
!
CALL RAIN_ICE_PART1 ( D, CST, PARAMI, ICEP, ICED, ELECP, ELECD, BUCONF,     &
                      OELEC, OSEDIM_BEARD, PTHVREFZIKB,                     &
                      PTSTEP, KRR, PEXN,                                    &
                      PDZZ, PRHODJ, PRHODREF, PPABST, PCIT, PCLDFR,         &
                      PICLDFR, PSSIO,                                        &
                      PHLC_HRC, PHLC_HCF, PHLI_HRI, PHLI_HCF,               &
                      PTHT, PRT, PTHS, PRS,                                 &
                      PINPRC, PINPRR, PEVAP3D,                              &
                      PINPRS, PINPRG, PRAINFR, PSIGS,               &
                      ZRCRIAUTI, ZRCRIAUTC,                                 &
                      TBUDGETS, KBUDGETS,                                   &
                      PQCT, PQRT, PQIT, PQST, PQGT,           &
                      PQCS, PQRS, PQIS, PQSS, PQGS,           &
                      PEFIELDW,                              &
                      PSEA, PTOWN, PCONC3D,                                 &
                      PINPRH, PFPR, PQHT, PQHS,                             &
                      ZT, ZZ_LVFACT, ZZ_LSFACT, ZWR, ZWTH, ZCONC3D, LLMICRO,&
                      ZZ_RVHENI, ZZZZ )
!
CALL ICE4_PACK(D, CST, PARAMI, ICEP, ICED, BUCONF,               &
               PTSTEP, KRR, OELEC, LLMICRO, OELEC, PEXN, &
               PRHODREF, PPABST, PCIT, PCLDFR, &
               PHLC_HCF, PHLC_HRC, PHLI_HCF, PHLI_HRI,               &
               PTHS, PRS, &
               PEVAP3D,                                              &
               PRAINFR, PSIGS, ZWTH, ZWR,                            &
               PICLDFR, ZZZZ, ZCONC3D,                               &
               PSSIO, PSSIU, PIFR,                                   &
               ZBUDGETS, PLATHAM_IAGGS, ZRCRIAUTI, ZRCRIAUTC, &
               ZICENU)
!
CALL RAIN_ICE_PART3 ( D, CST, PARAMI, ICEP, ICED, ELECP, ELECD, BUCONF,     &
                      LIMAP, LIMAC, LIMAM,                                  &
                      OELEC, OSEDIM_BEARD, PTHVREFZIKB,                     &
                      PTSTEP, KRR,                                    &
                      PDZZ, PRHODJ, PRHODREF, PEXNREF, PPABST, PCIT, &
                      PTHT, PRT, PTHS, PRS,                                 &
                      PINPRC, PINPRR,                              &
                      PINPRS, PINPRG, PINDEP, PRAINFR,               &
                      TBUDGETS, KBUDGETS,                                   &
                      PQPIT, PQCT, PQRT, PQIT, PQST, PQGT, PQNIT,           &
                      PQPIS, PQCS, PQRS, PQIS, PQSS, PQGS, PQNIS,           &
                      PEFIELDW,                              &
                      PSEA, PTOWN,                                 &
                      PINPRH, PFPR, PQHT, PQHS,                             &
                      ZT, ZZ_LVFACT, ZZ_LSFACT, ZWR, ZWTH, ZCONC3D,        &
                      ZZ_RVHENI, ZBUDGETS )
!
IF (LHOOK) CALL DR_HOOK('RAIN_ICE', 1, ZHOOK_HANDLE)
!
END SUBROUTINE RAIN_ICE
