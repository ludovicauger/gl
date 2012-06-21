      SUBROUTINE SU926

      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMDIM   , ONLY : NDGNH    ,NDLON
      USE YOMCST   , ONLY : RG
      USE YOM926   , ONLY : CFNORO   ,CIDEN    ,NJOB     ,NSEGM    ,
     &            NCLIMA   ,NOROG    ,NDOM     ,RCORD    ,WSMAX2   ,
     &            WDMAX2   ,WCMAX2   ,LSPCH    ,LNEIG1   ,LNEIG2   ,
     &            LANISO   ,LTPREC
      USE YOMCT0B  , ONLY : LECMWF

#ifdef DOC

!**** *SU926*   - Routine to initialize Common YOM926

!     Purpose.
!     --------
!           Read namelist NAM926
!**   Interface.
!     ----------
!        *CALL* *SU926

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        COMMON YOM926
!        COMMON YOMCST
!        COMMON YOMLUN
!        COMMON PARDIM
!        COMMON YOMDIM

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!      Called by NOEUD.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Ryad El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 92-11-20
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        Modified by R. Bubnova   : 93-12-11 Set-up defaults for ALADIN domain
!        Modified by D. Banciu    : 94-01-20 Set-up defaults for precipitation
!                                                  interpolation
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
#include "nam926.h"
!      ----------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------


!        1.1 Set implicit default values

      NJOB  = 0
      NSEGM = NDGNH*NDLON
      NCLIMA= 0
      NOROG = 1
      NDOM  = 1
      CFNORO = 'ANAPURNA'
      RCORD = 300.*RG
      WSMAX2 = -999.
      WDMAX2 = -999.
      WCMAX2 = -999.
      LSPCH = .FALSE.
      LNEIG1= .TRUE.
      LNEIG2= .TRUE.
      LANISO= .TRUE.
      CIDEN='ARP926'
      LTPREC= .FALSE.

!        1.2 Modify default values according to LECMWF


      IF (LECMWF) THEN
      ELSE
      ENDIF


!*       2.    Modifies default values.
!              ------------------------

      CALL POSNAM(NULNAM,'NAM926')
      READ(NULNAM,NAM926)

      IF (NCLIMA.EQ.0) THEN
        IF (NOROG.EQ.0) THEN
          WRITE(NULOUT,*) ' WRONG COMBINATION (NCLIMA,NOROG)'
          WRITE(NULOUT,*) ' NCLIMA = ', NCLIMA, ' NOROG = ', NOROG
          CALL ABOR1('SU926: ABOR1 CALLED')
        ELSEIF (NOROG.EQ.2) THEN
          WRITE (NULOUT,*) ' THE COMBINATION NCLIMA=0 AND NOROG=2 IS'
          WRITE (NULOUT,*) ' FORBIDDEN ; PLEASE RERUN WITH NCLIMA=1 '
          WRITE (NULOUT,*) ' PREFERABLY AFTER HAVING RERUN NCONF=923'
          WRITE (NULOUT,*) ' WITH YOUR OROGRAPHY AS ADDITIONAL INPUT'
          CALL ABOR1('SU926: ABOR1 CALLED')
        ENDIF
      ENDIF

      IF ( (NOROG.EQ.1).AND.(NCLIMA.EQ.1) ) THEN
        WRITE(NULOUT,*) ' WRONG COMBINATION (NCLIMA,NOROG)'
        WRITE(NULOUT,*) ' NCLIMA = ', NCLIMA, ' NOROG = ', NOROG
        CALL ABOR1('SU926: ABOR1 CALLED')
      ENDIF
      IF ( (NJOB.NE.0).AND.(NJOB.NE.1).AND.(NJOB.NE.2) ) THEN
        WRITE(NULOUT,*) ' WHAT JOB INSIDE 926 DO YOU WISH ? '
        CALL ABOR1('SU926: ABOR1 CALLED')
      ENDIF


!*       3.    Print final values.
!              -------------------

      WRITE(UNIT=NULOUT,FMT='('' COMMON YOM926 '')')
      WRITE(UNIT=NULOUT,FMT='('' LSPCH  = '',L2
     &     ,'' LNEIG1 = '',L2,'' LNEIG2 = '',L2,'' LANISO = '',L2
     &     ,'' LTPREC = '',L2)')
     & LSPCH,LNEIG1,LNEIG2,LANISO,LTPREC
      WRITE(UNIT=NULOUT,FMT='('' NJOB   = '',I6,'' NSEGM  = '',I6
     &     ,'' NCLIMA = '',I6,'' NOROG  = '',I6)')
     & NJOB,NSEGM,NCLIMA,NOROG
      WRITE(UNIT=NULOUT,FMT='('' CFNORO = '',A16)') CFNORO
      WRITE(UNIT=NULOUT,FMT='('' CIDEN  = '',A16)') CIDEN
      WRITE(UNIT=NULOUT,FMT='('' RCORD  = '',F9.2,'' WSMAX2 = '',F9.2
     &     ,'' WDMAX2 = '',F9.2,'' WCMAX2 = '',F9.2)')
     & RCORD,WSMAX2,WDMAX2,WCMAX2
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SU926
