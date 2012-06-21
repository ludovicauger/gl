      SUBROUTINE MDLDDR

!**** SUBROUTINE MDLDDR - PROCESS MODEL DDR'S

!        D. VASILJEVIC     ECMWF     14/06/94

!     PURPOSE
!     -------

!        PROCESS THE DDR'S ON THE MODEL SPECTRAL FILE

!**   INTERFACE
!     ---------

!        MDLDDR IS CALLED FROM

!     METHOD
!     ------

!     THE SPECTRAL FILE IS REWOUND, AND THE MODEL GRID DESCRIPTOR RECORD
!     IS READ.

!     EXTERNALS
!     ---------

!        IOREQ   - READ BLOCKED SEQUENTIAL FILE
!        CHECKIO - CHECK COMPLETION OF I/O

!-----------------------------------------------------------------------



#include "implic.h"
#ifdef OCMA
      REAL
     & ZMDR    (JPXSDDRL)

!-----------------------------------------------------------------------

      INTEGER
     & IMDR    (JPXSDDRL)

!-----------------------------------------------------------------------

      EQUIVALENCE
     & (ZMDR(1),IMDR(1))
!*
!-----------------------------------------------------------------------

!        1.       PROCESS DDR'S
!                 -------------


!*          1.1   OPEN UP MODEL SPECTRAL FILE

      ISPECUS  = 0
      ILENIN   = 1
      ILENOUT  = ILENIN
      IUNIT    = NSPECIO
      CLUNIT   = CSPECIO
      CLFILEN  = 'ORDINARY'
      IFILETYP = NFILETYP( 2)
      IORQTYP  = NIORQTYP( 3)
      CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &           ZMDR,ILENIN,ILENOUT,ISPECUS)
      NSPECIO = IUNIT

!*          1.2   READ DDRS


!*          1.2.1 FIRST DDR

      ILENIN   = NMXSDDRL
      ILENOUT  = ILENIN
      IORQTYP  = NIORQTYP(11)
      IFILETYP = NFILETYP( 2)
      ISPECUS  = 0
      CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &           ZMDR,ILENIN,ILENOUT,ISPECUS)
      IF(ISPECUS.NE.-1)                THEN
        IF(ISPECUS.NE.0)                 THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE MDLDDR; IO ERROR'')')
          WRITE(NOUT,'('' UNIT STATUS='',I10)') ISPECUS
          WRITE(NOUT,'('' UNIT NO.   ='',I10)') IUNIT
          WRITE(NOUT,'('' UNIT NAME  ='',A)')   CLUNIT
          CALL ENDRUN
        ENDIF
      ENDIF


!*          1.2.2 SECOND DDR

      ILENIN   = NMXSDDRL
      ILENOUT  = ILENIN
      IUNIT    = NSPECIO
      CLUNIT   = CSPECIO
      IORQTYP  = NIORQTYP(11)
      IFILETYP = NFILETYP( 2)
      ISPECUS  = 0
      CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &           ZMDR,ILENIN,ILENOUT,ISPECUS)
      IF(ISPECUS.NE.-1)                THEN
        IF(ISPECUS.NE.0)                 THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE MDLDDR; IO ERROR'')')
          WRITE(NOUT,'('' UNIT STATUS='',I10)') ISPECUS
          WRITE(NOUT,'('' UNIT NO.   ='',I10)') IUNIT
          WRITE(NOUT,'('' UNIT NAME  ='',A)')   CLUNIT
          CALL ENDRUN
        ENDIF
      ENDIF

!*          1.2.3 THIRD DDR

      ILENIN   = NMXSDDRL
      ILENOUT  = ILENIN
      IUNIT    = NSPECIO
      CLUNIT   = CSPECIO
      IORQTYP  = NIORQTYP(11)
      IFILETYP = NFILETYP( 2)
      ISPECUS  = 0
      CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &           ZMDR,ILENIN,ILENOUT,ISPECUS)
      IF(ISPECUS.NE.-1)                THEN
        IF(ISPECUS.NE.0)                 THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE MDLDDR; IO ERROR'')')
          WRITE(NOUT,'('' UNIT STATUS='',I10)') ISPECUS
          WRITE(NOUT,'('' UNIT NO.   ='',I10)') IUNIT
          WRITE(NOUT,'('' UNIT NAME  ='',A)')   CLUNIT
          CALL ENDRUN
        ENDIF
      ENDIF

!*          1.3   FIND TABLES IN DDR

      NLATM  = IMDR(12)
      IROW   = NLATM/2
      ILONTB = IMDR(15)
      ILTLN  = IMDR(16)
      INOR   = 1
      ISOU   = NLATM+2

!*          1.4   EXTRACT ROW LATITUDES, NUMBER OF LONGITUDE POINTS
!                 AND START AND END LONGITUDES. REMOVE SMALL POSITIVE
!                 ROUNDING PRESENT ON END LONGITUDES IN DDR

      DO JLAT=1,IROW
        INOR=INOR+1
        ISOU=ISOU-1

        ALAT(INOR) =ZMDR(ILTLN+JLAT*6-6)
        ALAT(ISOU) =ZMDR(ILTLN+JLAT*6-3)

        WLONM(INOR)=ZMDR(ILTLN+JLAT*6-5)
        WLONM(ISOU)=ZMDR(ILTLN+JLAT*6-2)

        ELONM(INOR)=ZMDR(ILTLN+JLAT*6-4)-2.E-12
        ELONM(ISOU)=ZMDR(ILTLN+JLAT*6-1)-2.E-12

        NLON(INOR) =IMDR(ILONTB+JLAT*2-2)
        NLON(ISOU) =IMDR(ILONTB+JLAT*2-1)
      ENDDO

      ALAT (NLATM+2)=-90.
      NLON (NLATM+2)=NLON(NLATM+1)
      WLONM(NLATM+2)=WLONM(NLATM+1)
      ELONM(NLATM+2)=ELONM(NLATM+1)

      ALAT (1)      =90.
      NLON (1)      =NLON (2)
      WLONM(1)      =WLONM(2)
      ELONM(1)      =ELONM(2)

!*          1.5   CLOSE MODEL SPECTRAL FILE

      ILENIN   = 1
      ILENOUT  = ILENIN
      ISPECUS  = 0
      IORQTYP  = NIORQTYP(31)
      CLFILEN  = 'ORDINARY'
      IFILETYP = NFILETYP( 2)
      CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &           ZMDR,ILENIN,ILENOUT,ISPECUS)
#endif

      RETURN
      END SUBROUTINE MDLDDR
