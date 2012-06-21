SUBROUTINE SUERCOOB

!**** SUBROUTINE SUERCOOB - SET-UP OBSERVATION ERROR CORRELATION

!          D. VASILJEVIC     ECMWF          24/1/1990

!*    METHOD
!     ------
!        READ COEFFICIENTS FROM A FILE AND DEFINE OBS. CORRELATION INFO. TABLE

!*    EXTERNALS
!     ---------
!        SUERCOOB IS CALLED BY SUBROUTINE SUOBS

!     Modifications:
!        F. Bouttier   28-05-96 : Clean NSTAMO option, remove namelist NAMEROB.
!        M.Hamrud      23-10-97 : Message passing
!        D.Dent        00-09-01 : convert from MPE to MPL

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMCMA   , ONLY : NMXOTP
USE YOMLUN   , ONLY : NULTMP   ,NULERR
USE YOMCOCTP , ONLY : NTEMP
USE YOMEROB  , ONLY : NRZPAR   ,RCZR     ,RCXR     ,&
            &RCZRCOR  ,NRZVAR   ,NZA1     ,NZA2
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
USE YOMMPI   , ONLY : MREALT
USE YOMTAG   , ONLY : MTAGERC
USE MPL_MODULE


IMPLICIT NONE

REAL_B ::    ZA(NZA1,NZA2)
REAL_B ::    ZBUF(NZA1*NZA2+1+SIZE(NRZPAR))

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBLEN, IERR, ILEN, IMSGLEN, IOMASTER, &
             &IST, ITAG, J, JROC, JVAR

!     ------------------------------------------------------------------

!         1.      GET COEFFICIENTS FOR OBS. ERROR CORRELATION
!                 -------------------------------------------

!       Read file informations (DDR)
IBLEN = SIZE(ZBUF)
IOMASTER = 1
ITAG = MTAGERC
IF (MYPROC == IOMASTER) THEN
  OPEN(UNIT=NULTMP,ACTION='READ',STATUS='OLD',FILE='rszcoef_fmt')
  READ(NULTMP,'(I5)') NRZVAR
  READ(NULTMP,'(10I5)')(NRZPAR(J),J=1,NRZVAR)

!       Read the coefficients
  DO JVAR=1,NRZVAR
    READ(NULTMP,'(3E25.15)') (ZA(J,JVAR),J=1,NRZPAR(JVAR))
  ENDDO

!       Store them into appropriate arrays
  RCZR   (1:NRZPAR(1)) = ZA(1:NRZPAR(1),1)
  RCXR   (1:NRZPAR(2)) = ZA(1:NRZPAR(2),2)
  RCZRCOR(1:NRZPAR(3)) = ZA(1:NRZPAR(3),3)

  CLOSE(NULTMP)
  IF(NPROC > 1) THEN

!         Fill message passing buffer

    IST = 1
    ZBUF(IST) = NRZVAR
    IST = IST+1
    ZBUF(IST:IST+NRZVAR-1) = NRZPAR(1:NRZVAR)
    IST = IST+NRZVAR
    ZBUF(IST:IST+NRZPAR(1)-1) = RCZR   (1:NRZPAR(1))
    IST = IST+NRZPAR(1)
    ZBUF(IST:IST+NRZPAR(2)-1) = RCXR   (1:NRZPAR(2))
    IST = IST+NRZPAR(2)
    ZBUF(IST:IST+NRZPAR(3)-1) = RCZRCOR(1:NRZPAR(3))
    IST = IST+NRZPAR(3)
    ILEN = IST-1

!         Send to all other processors

    DO JROC=2,NPROC
      CALL MPL_SEND(ZBUF(1:ILEN),KDEST=NPRCIDS(JROC),KTAG=ITAG, &
             &   CDSTRING='SUERCOOB:')
    ENDDO
  ENDIF
ELSEIF (MYPROC >= 2) THEN

!       Recieve from reading processor

  CALL MPL_RECV(ZBUF(1:IBLEN),KSOURCE=NPRCIDS(IOMASTER),KTAG=ITAG, &
   & KOUNT=IMSGLEN,CDSTRING='SUERCOOB:')
  IST = 1
  NRZVAR = NINT(ZBUF(IST))
  IST = IST+1
  NRZPAR(1:NRZVAR) = NINT(ZBUF(IST:IST+NRZVAR-1))
  IST = IST+NRZVAR
  RCZR   (1:NRZPAR(1)) = ZBUF(IST:IST+NRZPAR(1)-1)
  IST = IST+NRZPAR(1)
  RCXR   (1:NRZPAR(2)) = ZBUF(IST:IST+NRZPAR(2)-1)
  IST = IST+NRZPAR(2)
  RCZRCOR(1:NRZPAR(3)) = ZBUF(IST:IST+NRZPAR(3)-1)
  IST = IST+NRZPAR(3)
  ILEN = IST-1
  IF (ILEN /= IMSGLEN) THEN
    WRITE(NULERR,*) 'ILEN=',ILEN,' IMSGLEN=',IMSGLEN
    CALL ABOR1('SUERCOOB : RECIEVED WRONG LENGTH MESSAGE')
  ENDIF
ENDIF


RETURN
END SUBROUTINE SUERCOOB
