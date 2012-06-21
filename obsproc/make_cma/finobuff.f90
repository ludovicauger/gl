      SUBROUTINE FINOBUFF(CDRUN,CDFILE,KSLOT)

!**** SUBROUTINE FINOBUFF - FINISH PROCESSING OUTPUT BUFR FILE

!        D. VASILJEVIC   ECMWF     15/10/93

!     PURPOSE
!     -------

!        FINISH PROCESSING OUTPUT BUFR FILE

!**   INTERFACE
!     ---------

!        CALL FINOBUFF(CDRUN,CDFILE,KSLOT)
!     WHERE:
!           CDRUN  = RUN TYPE
!           CDFILE = FILE TYPE (OBS. CONTENT DEPENDENT)
!           KSLOT  = TIME SLOT INDEX

!        FINOBUFF IS CALLED BY SUBROUTINE

!     METHOD
!     ------

!        THE UNIT IS CLOSED.

!     EXTERNALS
!     ---------

!        IOREQ - IO

!-----------------------------------------------------------------------


      USE YOMCIOD  , ONLY : CCONVIO  ,CTOVSIO  ,CATOVIO  ,
     &            CSCATIO  ,CSSMIIO  ,CGEOSIO  ,CA1BUIO  ,CA2BUIO  ,
     &            CFBBOI   ,CTEMPBF
      USE YOMIOD   , ONLY : NOUT     ,NCONVIO  ,NTOVSIO  ,NATOVIO  ,
     &            NSCATIO  ,NSSMIIO  ,NGEOSIO  ,NA1BUIO  ,NA2BUIO  ,
     &            NTEMPBF  ,NFBBOI   ,NIORQTYP ,NFILETYP

#include "implic.h"
      CHARACTER*14 CLUNIT
      CHARACTER*(*)
     & CDRUN,CDFILE

!-----------------------------------------------------------------------

      REAL
     & ZREC(1)
!*
!-----------------------------------------------------------------------

!        1.             FINISH PROCESSING OUTPUT BUFR FILE
!                       ----------------------------------

      WRITE(NOUT,'(''0SUBROUTINE FINOBUFF'')')
      WRITE(NOUT,'('' FINISH OUTPUT BUFR FILE PROCESSING'')')

!*          1.0         SEE WHAT FILE

      IF(CDFILE.EQ.'CONV OBS')      THEN
        WRITE(NOUT,'('' CONVENTIONAL OUTPUT BUFR FILE'')')
        IUNIT  = NCONVIO(KSLOT)
        CLUNIT = CCONVIO(KSLOT)
      ELSEIF(CDFILE.EQ.'TOVS OBS') THEN
        WRITE(NOUT,'('' TOVS OUTPUT BUFR FILE'')')
        IUNIT  = NTOVSIO(KSLOT)
        CLUNIT = CTOVSIO(KSLOT)
      ELSEIF(CDFILE.EQ.'ATOV OBS') THEN
        WRITE(NOUT,'('' ATOVS OUTPUT BUFR FILE'')')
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
        WRITE(NOUT,'('' FEEDBACK OBS. AUXILIARY BUFR FILE'')')
        IUNIT  = NFBBOI (KSLOT)
        CLUNIT = CFBBOI (KSLOT)
      ELSEIF(CDFILE.EQ.'TEMP. BF') THEN
        WRITE(NOUT,'('' TEMPORARY BUFR FILE'')')
        IUNIT  = NTEMPBF(KSLOT)
        CLUNIT = CTEMPBF(KSLOT)
      ELSE
        WRITE(NOUT,'(''0ERROR IN FINIBUFF'')')
        WRITE(NOUT,'('' NOT KNOWN FILE TYPE'')')
        WRITE(NOUT,'('' EXPECTED FILE CONTENT:'',A)') CDFILE
        CALL ENDRUN
      ENDIF

!*          1.1         CLOSE THE UNIT

      ILENIN   = 1
      ILENOUT  = ILENIN
      IUNITS   = 0
      IORQTYP  = NIORQTYP(31)
      CLFILEN  = 'BUFR'
      IFILETYP = NFILETYP( 3)
      CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &           ZREC,ILENIN,ILENOUT,IUNITS)
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE FINOBUFF
