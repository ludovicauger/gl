      SUBROUTINE SUEINI


      USE YOMARG   , ONLY : NARGS
      USE YOMCT0   , ONLY : LFPART2  ,NCONF    ,NSTOP    ,LADJORO  ,
     &            LOBSC1   ,LELAM
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMINI   , ONLY : NEINI    ,LBIAS    ,LINCR

#ifdef DOC

!**** *SUEINI*  - INITIALIZE COMMON YEMINI

!     PURPOSE
!     -------
!      INITIALIZE CONTROL VARIABLES FOR INITIALIZATION

!**   INTERFACE
!     ---------
!        *CALL* *SUEINI*

!     EXTERNALS:
!     ----------
!                SUEDFI - INITIALIZE DIGITAL FILTERING VARIABLES
!                SUENMI - INITIALIZE NMI VARIABLES FOR ALADIN (to be coded !)


!     EXPLICIT ARGUMENTS : None
!     ------------------

!     IMPLICIT ARGUMENTS : Common YEMINI, YOMCT0, YOMNMIA, YOMARG, YOMLUN
!     ------------------

!     REFERENCE
!     ---------
!     ARPEGE/ALADIN documentation

!     AUTHOR
!     ------
!     Gabor Radnoti GMAP/MICECO

!     MODIFICATIONS
!     -------------
!      Original: 1992.12.24
!      R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!      R. El Khatib : 93-05-06 Set-up through command line
!      F.Rabier     : 94-01-13 ECMWF var. defaults, incremental 3d/4d var.
!      and J-N Thepaut          ( moved from SUNMI by D. Giard )
!      D. Giard     : 94-11-02 control of NEINICL / NEINI
!      V. Ivanovici : 95-01-19 switches for incremental initialization :
!      and D. Giard            LBIAS , LINCR
!      D. Giard     : 96-01-18 initialization for boundary fields suppressed
!      D. Giard     : 97-06-27 call to SUENMI suppressed
!     -------------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
#include "namini.h"

!*      1. SET UP DEFAULT VALUES FOR YEMINI
!          --------------------------------

!        1.1 Set implicit default values

      NEINI=0
      LBIAS=.FALSE.
      LINCR=.FALSE.

!        1.2 Modify default values according to LECMWF

      IF (LECMWF) THEN
        IF (NCONF.EQ.1.AND.LOBSC1) THEN
          IF (LADJORO) THEN
            NEINI=1
          ELSE
            NEINI=0
          ENDIF
        ENDIF
      ELSE
        IF (NARGS.NE.0) THEN
          IF (NCONF.EQ.1) NEINI=1
        ENDIF
      ENDIF

!*      2. READ NAMINI
!          -----------

      CALL POSNAM(NULNAM,'NAMINI')
      READ(NULNAM,NAMINI)

      IF (LFPART2) NEINI=0
      IF (NEINI.LT.0.OR.NEINI.GT.4)
     &  CALL ABOR1(' SUEINI : ILLEGAL VALUE FOR NEINI !')
      IF (NEINI.NE.2.AND.NEINI.NE.4) THEN
        LBIAS= .FALSE.
        LINCR= .FALSE.
      ENDIF
      IF (LBIAS) THEN
        LINCR= .FALSE.
        NSTOP= 0
      ENDIF

!*      3. PRINT FINAL VALUES AND WARNING
!          -------------------------------

      WRITE(UNIT=NULOUT,FMT='(/,'' ****COMMON /YEMINI/****'')')
      WRITE(UNIT=NULOUT,FMT='('' NEINI = '',I1)') NEINI

      IF (NEINI.EQ.0)
     &  WRITE(UNIT=NULOUT,FMT='('' INITIAL FIELDS ARE NOT INITIALIZED'',
     &  '' IN ARPEGE/ALADIN'')')
      IF (NEINI.EQ.1)
     &  WRITE(UNIT=NULOUT,FMT='('' INITIAL FIELDS ARE INITIALIZED'',
     &  '' BY NMI IN ARPEGE/ALADIN'')')
      IF (NEINI.EQ.2)
     &  WRITE(UNIT=NULOUT,FMT='('' INITIAL FIELDS ARE INITIALIZED'',
     &  '' BY DFI IN ARPEGE/ALADIN'')')
      IF (NEINI.EQ.3)
     &  WRITE(UNIT=NULOUT,FMT='('' INITIAL FIELDS ARE NOT INITIALIZED'',
     &  '' BUT NORMAL MODES ARE COMPUTED'')')
      IF (NEINI.EQ.4)
     &  WRITE(UNIT=NULOUT,FMT='('' INITIAL FIELDS ARE INITIALIZED'',
     &  '' BY DFI AND NORMAL MODES ARE COMPUTED'')')
      IF (LBIAS)
     &  WRITE(UNIT=NULOUT,FMT='('' COMPUTING INITIALIZATION INCREMENT'',
     &  '' ; NSTOP RESET TO 0 !!'')')
      IF (LINCR)
     &  WRITE(UNIT=NULOUT,FMT='('' INCREMENTAL INITIALIZATION'')')

!*      4.  CALL LOWER LEVEL SET UP
!          -----------------------

      IF (LELAM) THEN
        IF (NEINI.EQ.2.OR.NEINI.EQ.4) CALL SUEDFI
!       IF (NEINI.EQ.1.OR.NEINI.EQ.3.OR.NEINI.EQ.4) CALL SUENMI
        IF (NEINI.EQ.1.OR.NEINI.EQ.3.OR.NEINI.EQ.4)
     &    CALL ABOR1(' SUEINI : NMI NOT CODED IN ALADIN !')
      ELSE
        IF (NEINI.EQ.2.OR.NEINI.EQ.4) CALL SUEDFI
      ENDIF

      RETURN
      END SUBROUTINE SUEINI
