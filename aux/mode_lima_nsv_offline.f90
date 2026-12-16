!MNH_LIC Copyright 1994-2026 CNRS, Meteo-France and Universite Paul Sabatier
!MNH_LIC This is part of the Meso-NH software governed by the CeCILL-C licence
!MNH_LIC version 1. See LICENSE, CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt
!MNH_LIC for details. version 1.
!-----------------------------------------------------------------
MODULE MODE_LIMA_NSV_OFFLINE
!
!> @file
!!    MODE_LIMA_NSV_OFFLINE - description of the scalar variables used by LIMA, for offline use
!!
!!    The number and the order of the LIMA scalar variables depend on the LIMA configuration
!!    (they are set by LIMA_UPDATE_NSV, called by INI_PHYEX). These routines give them to an
!!    offline driver (python binding):
!!      - LIMA_NSV_OFFLINE_GET_SIZE: number of LIMA scalar variables
!!      - LIMA_NSV_OFFLINE_GET_NAMES: name of each variable (NC, NR, CCN_FREE01, CCN_ACTI01,
!!        SCAVMASS, NI or NI01..., NS, NG, NH, IFN_FREE01, IFN_NUCL01, IMM_NUCL01, HOM_HAZE, SPRO),
!!        in the order of the LIMA scalar variables
!!
!!    AUTHOR
!!    ------
!!      S. Riette
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    Nov 2026
!
IMPLICIT NONE
!
PRIVATE
PUBLIC :: LIMA_NSV_OFFLINE_GET_SIZE, LIMA_NSV_OFFLINE_GET_NAMES
!
CONTAINS
!
SUBROUTINE LIMA_NSV_OFFLINE_GET_SIZE(KSV)
  !Returns the number of LIMA scalar variables
  USE MODD_NSV, ONLY: TNSV
  INTEGER, INTENT(OUT) :: KSV
  KSV=TNSV%NSV_LIMA
END SUBROUTINE LIMA_NSV_OFFLINE_GET_SIZE
!
SUBROUTINE LIMA_NSV_OFFLINE_GET_NAMES(KSV, HNAMES)
  !Returns the names of the LIMA scalar variables
  USE MODD_NSV, ONLY: TNSV
  USE MODD_PARAM_LIMA, ONLY: PARAM_LIMA
  USE MODD_IO, ONLY: NVERB_FATAL
  USE MODE_MSG, ONLY: PRINT_MSG
  INTEGER,                          INTENT(IN)  :: KSV
  CHARACTER(LEN=16), DIMENSION(KSV), INTENT(OUT) :: HNAMES
  !
  INTEGER :: IOFF ! offset between the LIMA indexes and the indexes in HNAMES
  INTEGER :: INI  ! number of ice concentration variables
  !
  IF (KSV /= TNSV%NSV_LIMA) THEN
    CALL PRINT_MSG(NVERB_FATAL, 'GEN', 'LIMA_NSV_OFFLINE_GET_NAMES', 'wrong number of variables')
  ENDIF
  HNAMES(:)='?'
  IOFF=TNSV%NSV_LIMA_BEG-1
  IF (PARAM_LIMA%NMOM_C >= 2) HNAMES(TNSV%NSV_LIMA_NC-IOFF)='NC'
  IF (PARAM_LIMA%NMOM_R >= 2) HNAMES(TNSV%NSV_LIMA_NR-IOFF)='NR'
  IF (PARAM_LIMA%NMOD_CCN > 0) THEN
    CALL SET_SERIES(TNSV%NSV_LIMA_CCN_FREE, PARAM_LIMA%NMOD_CCN, 'CCN_FREE')
    CALL SET_SERIES(TNSV%NSV_LIMA_CCN_ACTI, PARAM_LIMA%NMOD_CCN, 'CCN_ACTI')
  ENDIF
  IF (PARAM_LIMA%LSCAV .AND. PARAM_LIMA%LAERO_MASS) HNAMES(TNSV%NSV_LIMA_SCAVMASS-IOFF)='SCAVMASS'
  IF (PARAM_LIMA%NMOM_I >= 2) THEN
    IF (PARAM_LIMA%LCRYSTAL_SHAPE) THEN
      INI=PARAM_LIMA%NNB_CRYSTAL_SHAPE
      CALL SET_SERIES(TNSV%NSV_LIMA_NI, INI, 'NI')
    ELSE
      HNAMES(TNSV%NSV_LIMA_NI-IOFF)='NI'
    ENDIF
  ENDIF
  IF (PARAM_LIMA%NMOM_S >= 2) HNAMES(TNSV%NSV_LIMA_NS-IOFF)='NS'
  IF (PARAM_LIMA%NMOM_G >= 2) HNAMES(TNSV%NSV_LIMA_NG-IOFF)='NG'
  IF (PARAM_LIMA%NMOM_H >= 2) HNAMES(TNSV%NSV_LIMA_NH-IOFF)='NH'
  IF (PARAM_LIMA%NMOD_IFN > 0) THEN
    CALL SET_SERIES(TNSV%NSV_LIMA_IFN_FREE, PARAM_LIMA%NMOD_IFN, 'IFN_FREE')
    CALL SET_SERIES(TNSV%NSV_LIMA_IFN_NUCL, PARAM_LIMA%NMOD_IFN, 'IFN_NUCL')
  ENDIF
  IF (PARAM_LIMA%NMOD_IMM > 0) THEN
    CALL SET_SERIES(TNSV%NSV_LIMA_IMM_NUCL, MAX(1, PARAM_LIMA%NMOD_IMM), 'IMM_NUCL')
  ENDIF
  IF (PARAM_LIMA%LHHONI) HNAMES(TNSV%NSV_LIMA_HOM_HAZE-IOFF)='HOM_HAZE'
  IF (PARAM_LIMA%LSPRO) HNAMES(TNSV%NSV_LIMA_SPRO-IOFF)='SPRO'
  !
  CONTAINS
  !
  SUBROUTINE SET_SERIES(KFIRST, KNUMBER, HPREFIX)
    !Names of a series of variables (prefix followed by the mode number)
    INTEGER,          INTENT(IN) :: KFIRST  ! LIMA index of the first variable
    INTEGER,          INTENT(IN) :: KNUMBER ! number of variables
    CHARACTER(LEN=*), INTENT(IN) :: HPREFIX ! prefix of the names
    INTEGER :: JSV
    DO JSV=1, KNUMBER
      WRITE(HNAMES(KFIRST-IOFF+JSV-1), '(A,I2.2)') HPREFIX, JSV
    ENDDO
  END SUBROUTINE SET_SERIES
  !
END SUBROUTINE LIMA_NSV_OFFLINE_GET_NAMES
!
END MODULE MODE_LIMA_NSV_OFFLINE
