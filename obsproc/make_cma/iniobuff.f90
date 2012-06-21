      SUBROUTINE INIOBUFF(CDRUN,CDFILE,KSLOT)

!**** SUBROUTINE INIOBUFF - INITIALISE OUTPUT BUFR FILE

!        D. VASILJEVIC   ECMWF     15/10/93

!     PURPOSE
!     -------

!        INITIALISE OUTPUT BUFR FILE

!**   INTERFACE
!     ---------

!        CALL INIOBUFF(CDRUN,CDFILE,KSLOT)
!     WHERE:
!           CDRUN = RUN TYPE
!           CDFILE= TYPE OF DATE IN THE FILE
!           KSLOT = TIME SLOT INDEX

!        INIOBUFF IS CALLED BY SUBROUTINE

!     METHOD
!     ------

!        THE UNIT FOR THE OUTPUT BUFR FILE IS INITIALISED.

!     EXTERNALS
!     ---------

!        IOREQ - HAT I/O ROUTINE

!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NPBFLI
      USE YOMCIOD  , ONLY : CCONVIO  ,CTOVSIO  ,CATOVIO  ,
     &            CSCATIO  ,CSSMIIO  ,CGEOSIO  ,CA1BUIO  ,CA2BUIO  ,
     &            CFBBOI   ,CTEMPBF
      USE YOMIOD   , ONLY : LBUFERIO ,NOUT     ,NCONVIO  ,NTOVSIO  ,
     &            NATOVIO  ,NSCATIO  ,NSSMIIO  ,NGEOSIO  ,NA1BUIO  ,
     &            NA2BUIO  ,NTEMPBF  ,NFBBOI   ,NIORQTYP ,NFILETYP

#include "implic.h"
      CHARACTER*14 CLUNIT
      CHARACTER*(*)
     & CDRUN,CDFILE

!-----------------------------------------------------------------------

      REAL
!    1 ZREC(JPBFLI)
     & ZREC(NPBFLI)

!-----------------------------------------------------------------------

      INTEGER
!    1 IREC(JPBFLI)
     & IREC(NPBFLI)

!-----------------------------------------------------------------------

!                            EQUIVALENCE
!    1 (IREC(1),ZREC(1))

!-----------------------------------------------------------------------

!        1.             OPEN OUTPUT BUFR FILE
!                       ---------------------

      WRITE(NOUT,'(''0SUBROUTINE INIOBUFF'')')
      WRITE(NOUT,'('' OUTPUT BUFR FILE INITIALISATION'')')

!*          1.0         SEE WHAT FILE

      IF(CDFILE.EQ.'CONV OBS')      THEN
        WRITE(NOUT,'('' CONVENTIONAL BUFR FILE'')')
        IUNIT  = NCONVIO(KSLOT)
        CLUNIT = CCONVIO(KSLOT)
      ELSEIF(CDFILE.EQ.'TOVS OBS') THEN
        WRITE(NOUT,'('' TOVS BUFR FILE'')')
        IUNIT  = NTOVSIO(KSLOT)
        CLUNIT = CTOVSIO(KSLOT)
      ELSEIF(CDFILE.EQ.'ATOV OBS') THEN
        WRITE(NOUT,'('' ATOVS BUFR FILE'')')
        IUNIT  = NATOVIO(KSLOT)
        CLUNIT = CATOVIO(KSLOT)
      ELSEIF(CDFILE.EQ.'SCAT OBS') THEN
        WRITE(NOUT,'('' SCATTEROMETER BUFR FILE'')')
        IUNIT  = NSCATIO(KSLOT)
        CLUNIT = CSCATIO(KSLOT)
      ELSEIF(CDFILE.EQ.'SSMI OBS') THEN
        WRITE(NOUT,'('' SSMI/TRMM BUFR FILE'')')
        IUNIT  = NSSMIIO(KSLOT)
        CLUNIT = CSSMIIO(KSLOT)
      ELSEIF(CDFILE.EQ.'GEOS OBS') THEN
        WRITE(NOUT,'('' GEOS BUFR FILE'')')
        IUNIT  = NGEOSIO(KSLOT)
        CLUNIT = CGEOSIO(KSLOT)
      ELSEIF(CDFILE.EQ.'AUX1 OBS') THEN
        WRITE(NOUT,'('' AUXILIARY (1) BUFR FILE'')')
        IUNIT  = NA1BUIO(KSLOT)
        CLUNIT = CA1BUIO(KSLOT)
      ELSEIF(CDFILE.EQ.'AUX2 OBS') THEN
        WRITE(NOUT,'('' AUXILIARY (2) BUFR FILE'')')
        IUNIT  = NA2BUIO(KSLOT)
        CLUNIT = CA2BUIO(KSLOT)
      ELSEIF(CDFILE.EQ.'F.B. OBS') THEN
        WRITE(NOUT,'('' FEEDBACK AUXILIARY OBS.'')')
        IUNIT  = NFBBOI (KSLOT)
        CLUNIT = CFBBOI (KSLOT)
      ELSEIF(CDFILE.EQ.'TEMP. BF') THEN
        WRITE(NOUT,'('' TEMPORARY BUFR AUXILIARY OBS.'')')
        IUNIT  = NTEMPBF(KSLOT)
        CLUNIT = CTEMPBF(KSLOT)
      ELSE
        WRITE(NOUT,'(''0ERROR IN INIOBUFF'')')
        WRITE(NOUT,'('' NOT KNOWN FILE TYPE'')')
        WRITE(NOUT,'('' EXPECTED FILE CONTENT:'',A)') CDFILE
        CALL ENDRUN
      ENDIF

!*          1.1         OPEN UNIT

      ILENIN = NPBFLI
      ILENOUT= ILENIN
      IUNITS = 0
      IORQTYP  = NIORQTYP( 5)
      CLFILEN  = 'BUFR'
      IFILETYP = NFILETYP( 3)
      IF(LBUFERIO)     THEN
        IORQTYP  = NIORQTYP( 4)
      ELSE
        IORQTYP  = NIORQTYP( 2)
      ENDIF
      CALL IOREQI(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &            IREC,ILENIN,ILENOUT,IUNITS)
!    1           ZREC,ILENIN,ILENOUT,IUNITS)
      IF(CDFILE.EQ.'CONV OBS')      THEN
        NCONVIO(KSLOT) = IUNIT
      ELSEIF(CDFILE.EQ.'TOVS OBS') THEN
        NTOVSIO(KSLOT) = IUNIT
      ELSEIF(CDFILE.EQ.'ATOV OBS') THEN
        NATOVIO(KSLOT) = IUNIT
      ELSEIF(CDFILE.EQ.'SCAT OBS') THEN
        NSCATIO(KSLOT) = IUNIT
      ELSEIF(CDFILE.EQ.'SSMI OBS') THEN
        NSSMIIO(KSLOT) = IUNIT
      ELSEIF(CDFILE.EQ.'GEOS OBS') THEN
        NGEOSIO(KSLOT) = IUNIT
      ELSEIF(CDFILE.EQ.'AUX1 OBS') THEN
        NA1BUIO(KSLOT) = IUNIT
      ELSEIF(CDFILE.EQ.'AUX2 OBS') THEN
        NA2BUIO(KSLOT) = IUNIT
      ELSEIF(CDFILE.EQ.'F.B. OBS') THEN
        NFBBOI (KSLOT) = IUNIT
      ELSEIF(CDFILE.EQ.'TEMP. BF') THEN
        NTEMPBF(KSLOT) = IUNIT
      ENDIF
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE INIOBUFF
