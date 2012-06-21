      SUBROUTINE SUINIF(KFILE)

!**** *SUINIF*  - Routine to initialize the fields of the model.

!     Purpose.
!     --------
!           Initialize the fields of the model.

!**   Interface.
!     ----------
!        *CALL* *SUINIF(KFILE)*

!        Explicit arguments :
!        --------------------
!        KFILE : an indicator for which  file is to be read
!               KFILE = 0 the CFNISH file is read
!               KFILE = 1 the CFNGSH file is read
!               KFILE = 2 the CFNRF  file is read
!               KFILE = 3 the CFNBS file is read (bias, for recursive dfi)
!               KFILE = 4 the CFNGG  file is read
!               KFILE = 5 the CFNPL  file is read
!               KFILE = 6 the CFNFGI file is read
!               KFILE = 7 the CFNANI file is read

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.     SUSPEC  - initialize spectral fields
!     ----------     SUGRIDF - initialize gridpoint fields
!                    SUGRCFU - initialize cum. fluxes from input file
!                    SUGRXFU - initialize inst. fluxes from input file


!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17


!     Author.
!     -------
!        Mats Hamrud   *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-11-14
!        Modified : 94-03-03 R. El Khatib (initialize fluxes from input file)
!        Modified : 94-05-16 C. Temperton (spectral RT option)
!        Modified : 94-06-30 M. Hamrud (upper air grid-point work file)
!        M. Hamrud  :  95-10-01 - Interface block for SUSPEC
!        Modified : 94-06-30 R. El Khatib (initial fluxes read from separate files)
!        E. Andersson 960425 : Provision for AN and FG gridpoint q
!        K. YESSAD: 97-06-13 : Call of SPECFITADM if DM.
!        L. Dragulanescu: 97-05 ALADIN 801
!     -----------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,LGPUA
      USE YOMCT0   , ONLY : LFPART2  ,NCONF    ,LARPEGEF ,LSPRT    ,
     &            LFBDAP   ,LMESSP   ,LELAM
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,
     &            SPW      ,SPS      ,SPSPD    ,SPSVD    ,SPSV     ,
     &            SPSP     ,SPOR
      USE YOMPHY   , ONLY : LREASUR
      USE YOMCFU   , ONLY : LCUMFU   ,LREACFU
      USE YOMXFU   , ONLY : LXFU     ,LREAXFU
      USE YEMSP    , ONLY : SPUB     ,SPVB

      IMPLICIT LOGICAL (L)


      INTERFACE
#include "suspec.h"
#include "sugridf.h"
      END INTERFACE

      REAL :: ZSPUB(1:NFLEVG), ZSPVB(1:NFLEVG)

!     ------------------------------------------------------------------


!*       0.    PRELIMINARY SPECTRAL FIT OF PRE-PROCESSED DATA
!              ----------------------------------------------

      IF (LFPART2) THEN
        IF(LARPEGEF) THEN
          IF (LMESSP) THEN
            CALL SPECFITADM
          ELSE
            CALL SPECFITASM
          ENDIF
        ELSE
          IF (LMESSP) THEN
            CALL SPECFITGDM
          ELSE
            CALL SPECFITGSM
          ENDIF
        ENDIF
      ENDIF

!*       1.    INITIALIZE SPECTRAL FIELDS
!              ---------------------------

      LLINOR=(NCONF.NE.131 .OR. LFPART2) .AND.
     &       (KFILE.NE.6 .AND. KFILE.NE.7)
      IF (LELAM) THEN
        LLFIRST=.TRUE.
        LLSPOR=.FALSE.
        CALL SUSPEC(LLFIRST,KFILE,SPVOR,SPDIV,SPT,SPQ,SPW,SPS,SPSV,SPSP,
     &            SPOR,SPSPD,SPSVD,ZSPUB,ZSPVB,LLINOR,LLSPOR)      
      ELSE
        CALL SUSPEC(LLFIRST,KFILE,SPVOR,SPDIV,SPT,SPQ,SPW,SPS,SPSV,SPSP,
     &            SPOR,SPSPD,SPSVD,SPUB,SPVB,LLINOR,LLSPOR)
      ENDIF

!     ------------------------------------------------------------------

!*       2.    INITIALIZE GRID POINT FIELDS
!              ----------------------------


!*       2.1   SURFACE
      IF(LREASUR) THEN
        CALL SUGRIDF(LLFIRST,KFILE,SPOR,LLINOR,LLSPOR)
      ENDIF

!*       2.2   UPPER AIR
      IF(LGPUA) THEN
        CALL SUGRIDU(KFILE)
      ENDIF

!*       2.3   COMPUTE RT FROM T AND Q
      IF (LSPRT) THEN
        IF( LMESSP )THEN
          IF (LELAM) THEN
            CALL ESPECRT(0)
          ELSE
            CALL SPECRTDM(0)
          ENDIF
        ELSE
          IF (LELAM) THEN
            CALL ESPECRT(0)
          ELSE
            CALL SPECRTSM(0)
          ENDIF
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       3.    INITIALIZE CUMULATED FLUXES FROM INPUT FILE
!              -------------------------------------------

      IF(LCUMFU.AND.LREACFU) THEN
        IF (LFBDAP) THEN
          CALL SUGRCFU(KFILE)
        ELSE
          IFILE=6
          CALL SUGRCFU(IFILE)
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       4.    INITIALIZE INSTANTANEOUS FLUXES FROM INPUT FILE
!              -----------------------------------------------

      IF(LXFU.AND.LREAXFU) THEN
        IF (LFBDAP) THEN
          CALL SUGRXFU(KFILE)
        ELSE
          IFILE=7
          CALL SUGRXFU(IFILE)
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       5. Final setting of spectral state variable in ALADIN case       
!           -------------------------------------------------------

      IF (LELAM) THEN
        DO JLEV=1, NFLEVG
           SPUB(JLEV)=ZSPUB(JLEV)
           SPVB(JLEV)=ZSPVB(JLEV)
        ENDDO
      ENDIF
!     --------------------------------------------------------------------
      RETURN
      END SUBROUTINE SUINIF

