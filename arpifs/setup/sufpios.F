      SUBROUTINE SUFPIOS


      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMCT0   , ONLY : NTASKS   ,LCRAYPVP ,LMLTSK   ,LMESSP
      USE YOMDIM   , ONLY : NFPPHYB  ,NFPDYNB
      USE YOMIOS   , ONLY : JPLWFIO  ,LTRACEIO
      USE YOMFPIOS , ONLY : CIOFPR   ,CIOFPW   ,CIOFPD   ,CIOFPP   ,
     &            CIOFPA   ,NIOFPR   ,NBLIOFPR ,NIOBFFPR ,NPCKFFPR ,
     &            NEXPBFPR ,NIOFPW   ,NBLIOFPW ,NIOBFFPW ,NPCKFFPW ,
     &            NEXPBFPW ,NIOFPD   ,NBLIOFPD ,NIOBFFPD ,NPCKFFPD ,
     &            NEXPBFPD ,NIOFPP   ,NBLIOFPP ,NIOBFFPP ,NPCKFFPP ,
     &            NEXPBFPP ,NIOFPA   ,NBLIOFPA ,NIOBFFPA ,NPCKFFPA ,
     &            NEXPBFPA ,NFPXFLD  ,LIOFPR   ,LIOFPW   ,LIOFPD   ,
     &            LIOFPP   ,LIOFPA
      USE YOMFPSC2 , ONLY : NFPROMAL ,NFPTBSRL
      USE YOMRFPDS , ONLY : NRFPOS
      USE YOMWFPDS , ONLY : NWFPOS
      USE YOMAFPDS , ONLY : NAFPOS

#ifdef DOC

!**** *SUFPIOS* - SET UP FOR USING WORK FILES ON POST-PROCESSING BUFFERS

!     Purpose.   TO SET UP COMMMON BLOCK YOMFPIOS WHICH CONTAINS   -
!     --------   PARAMETERS FOR USING THE MIO PACKAGE ON WORK
!                FILES. OPENS WORK FILES.

!**   Interface.
!     ----------
!        *CALL* *SUFPIOS*

!        Explicit arguments :  None.
!        --------------------

!        Implicit arguments :
!        --------------------
!         See #include below.

!     Method.
!     -------

!     Externals.
!     ----------
!      Calls MIOOPEN.
!      Is called by SUBFPOS.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentaion of the MIO package

!     Author.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     Modifications.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified : 95-11-08 R. El Khatib (NFPXFLD moved to YOMFPIOS)
!        Modified : 95-11-08 R. El Khatib (Cray switch)
!        Modified by K. YESSAD (MARCH 1997): parallelisation of FULL-POS.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
#include "namfpios.h"

!     ------------------------------------------------------------------

!*       1.    I/O PARAMETERS UNDER USER CONTROL.
!              ----------------------------------

!*       1.1   SET DEFAULT VALUES

      NFPXFLD=MAX(NFPDYNB,NFPPHYB)
      LIOFPR=.FALSE.
      CIOFPR='miofpaux'
      NPCKFFPR=1
      NEXPBFPR=6
      LIOFPW=.FALSE.
      CIOFPW='miofpwork'
      NPCKFFPW=1
      NEXPBFPW=6
      LIOFPD=.FALSE.
      CIOFPD='miofpdyn'
      NPCKFFPD=1
      NEXPBFPD=6
      LIOFPP=.FALSE.
      CIOFPP='miofpphy'
      NPCKFFPP=1
      NEXPBFPP=6
      LIOFPA=.FALSE.
      CIOFPA='miofpapa'
      NPCKFFPA=1
      NEXPBFPA=6

!*       1.2   READ NAMELIST.

      CALL POSNAM(NULNAM,'NAMFPIOS')
      READ(NULNAM,NAMFPIOS)

      IF (LIOFPR.AND.NRFPOS.EQ.0) LIOFPR=.FALSE.
      IF (LIOFPW.AND.NWFPOS.EQ.0) LIOFPW=.FALSE.
      IF (LIOFPA.AND.NAFPOS.EQ.0) LIOFPA=.FALSE.
      IF (LIOFPD.AND.NFPDYNB.EQ.0) LIOFPD=.FALSE.
      IF (LIOFPP.AND.NFPPHYB.EQ.0) LIOFPP=.FALSE.
      NFPXFLD=MIN(NFPXFLD,MAX(NFPDYNB,NFPPHYB))

      IF (LMESSP) THEN
        WRITE (NULOUT,*) ' SUFPIOS: DISTRIBUTED MEMORY. '
        WRITE (NULOUT,*) ' * IO SCHEME NOT AVAILABLE '
        WRITE (NULOUT,*) 
     &   ' * LIOFPR,LIOFPW,LIOFPA,LIOFPD,LIOFPP ARE RESET TO .FALSE. '
        LIOFPR=.FALSE.
        LIOFPW=.FALSE.
        LIOFPA=.FALSE.
        LIOFPD=.FALSE.
        LIOFPP=.FALSE.
      ENDIF

      IF(.NOT.LCRAYPVP) THEN
        LIOFPR=.FALSE.
        LIOFPW=.FALSE.
        LIOFPA=.FALSE.
        LIOFPD=.FALSE.
        LIOFPP=.FALSE.
      ENDIF

!     ------------------------------------------------------------------

!*       2.    PARAMETERS OUT OF USER CONTROL
!              ------------------------------

!*       2.1   AUXILARY FIELDS

      ILEN=NFPROMAL*NRFPOS
      NBLIOFPR=((ILEN-1)/JPLWFIO+1)*JPLWFIO
      NIOBFFPR=NTASKS

!*       2.2   WORKING FIELDS

      ILEN=NFPROMAL*NWFPOS
      NBLIOFPW=((ILEN-1)/JPLWFIO+1)*JPLWFIO
      NIOBFFPW=NTASKS

!*       2.3   DYNAMIC FIELDS

      ILEN=NFPROMAL*NFPDYNB
      NBLIOFPD=((ILEN-1)/JPLWFIO+1)*JPLWFIO
      NIOBFFPD=NTASKS

!*       2.4   PHYSIC FIELDS

      ILEN=NFPROMAL*NFPPHYB
      NBLIOFPP=((ILEN-1)/JPLWFIO+1)*JPLWFIO
      NIOBFFPP=NTASKS

!*       2.5   FIELDS FROM APACHE

      ILEN=NFPROMAL*NAFPOS
      NBLIOFPA=((ILEN-1)/JPLWFIO+1)*JPLWFIO
      NIOBFFPA=NTASKS

!     ------------------------------------------------------------------

!       3.    OPEN FILES.
!             -----------

      IF(LMLTSK) THEN
        IUSERS=NTASKS+1
      ELSE
        IUSERS=1
      ENDIF

      IF (LIOFPR) THEN
        CALL MIOOPEN(CIOFPR,NIOFPR,'RAW',NFPTBSRL,IUSERS,
     &   LTRACEIO,.TRUE.)
      ENDIF
      IF (LIOFPW) THEN
        CALL MIOOPEN(CIOFPW,NIOFPW,'RAW',NFPTBSRL,IUSERS,
     &   LTRACEIO,.TRUE.)
      ENDIF
      IF (LIOFPD) THEN
        CALL MIOOPEN(CIOFPD,NIOFPD,'RAW',NFPTBSRL,IUSERS,
     &   LTRACEIO,.TRUE.)
      ENDIF
      IF (LIOFPP) THEN
        CALL MIOOPEN(CIOFPP,NIOFPP,'RAW',NFPTBSRL,IUSERS,
     &   LTRACEIO,.TRUE.)
      ENDIF
      IF (LIOFPA) THEN
        CALL MIOOPEN(CIOFPA,NIOFPA,'RAW',NFPTBSRL,IUSERS,
     &   LTRACEIO,.TRUE.)
      ENDIF

! -------------------------------------------------------------------

!*       4.  PRINT OUT FINAL VALUES
!            ----------------------

      IF (LIOFPR) THEN
        WRITE(NULOUT,'('' CIOFPR = '',A)') CIOFPR
        WRITE(NULOUT,'('' NPCKFFPR = '',I6,'' NEXPBFPR = '',I6,
     &   '' NBLIOFPR = '',I6,'' NIOBFFPR = '',I6)')
     &   NPCKFFPR,NEXPBFPR,NBLIOFPR,NIOBFFPR
      ENDIF
      IF (LIOFPW) THEN
        WRITE(NULOUT,'('' CIOFPW = '',A)') CIOFPW
        WRITE(NULOUT,'('' NPCKFFPW = '',I6,'' NEXPBFPW = '',I6,
     &   '' NBLIOFPW = '',I6,'' NIOBFFPW = '',I6)')
     &   NPCKFFPW,NEXPBFPW,NBLIOFPW,NIOBFFPW
      ENDIF
      IF (LIOFPD) THEN
        WRITE(NULOUT,'('' CIOFPD = '',A)') CIOFPD
        WRITE(NULOUT,'('' NPCKFFPD = '',I6,'' NEXPBFPD = '',I6,
     &   '' NBLIOFPD = '',I6,'' NIOBFFPD = '',I6)')
     &   NPCKFFPD,NEXPBFPD,NBLIOFPD,NIOBFFPD
      ENDIF
      IF (LIOFPP) THEN
        WRITE(NULOUT,'('' CIOFPP = '',A)') CIOFPP
        WRITE(NULOUT,'('' NPCKFFPP = '',I6,'' NEXPBFPP = '',I6,
     &   '' NBLIOFPP = '',I6,'' NIOBFFPP = '',I6)')
     &   NPCKFFPP,NEXPBFPP,NBLIOFPP,NIOBFFPP
      ENDIF
      IF (LIOFPA) THEN
        WRITE(NULOUT,'('' CIOFPA = '',A)') CIOFPA
        WRITE(NULOUT,'('' NPCKFFPA = '',I6,'' NEXPBFPA = '',I6,
     &   '' NBLIOFPA = '',I6,'' NIOBFFPA = '',I6)')
     &   NPCKFFPA,NEXPBFPA,NBLIOFPA,NIOBFFPA
      ENDIF
      WRITE(NULOUT,'('' NFPXFLD = '',I6)') NFPXFLD

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUFPIOS
