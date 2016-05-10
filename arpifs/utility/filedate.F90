SUBROUTINE FILEDATE(CDFILESH,CDFILEGG,KUNIT,KUDATE,KUSSSS,KSTEP)

!**** *FILEDATE*   - Routine to extract the date of a file

!     Purpose.
!     --------
!           To extract the date of a file
!**   Interface.
!     ----------
!        *CALL* *FILEDATE*

!        Explicit arguments :
!        --------------------
!        CDFILESH : File name for spectral fields
!        CDFILEGG : File name for gridpoint fields (optional)
!        KUNIT    : Logical unit number for an input file
!        KUDATE : date in file
!        KUSSSS : time in file
!        KSTEP  : forecast range in file

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Ryad El Khatib *METEO-FRANCE*
!      Original : 09-Apr-2015 from suarg

!     Modifications.
!     --------------
!      R. El Khatib 08-Dec-2015 KSTEP as argument
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMARG   , ONLY : NGRIBFILE
USE YOMLUN   , ONLY : NULOUT
USE YOMMP0   , ONLY : MYPROC
USE IOSTREAM_MIX , ONLY : SETUP_IOSTREAM, SETUP_IOREQUEST,  &
 & CLOSE_IOSTREAM, TYPE_IOSTREAM , TYPE_IOREQUEST, IO_INQUIRE, &
 & CLOSE_IOREQUEST
USE MPL_MODULE, ONLY : MPL_BROADCAST
USE FA_MOD   , ONLY : JD_YEA, JD_MON, JD_DAY, JD_SEM, JD_SET

!     ------------------------------------------------------------------

IMPLICIT NONE

!     ------------------------------------------------------------------

CHARACTER(LEN=*), INTENT(IN) :: CDFILESH
CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: CDFILEGG
INTEGER(KIND=JPIM), INTENT(IN), OPTIONAL :: KUNIT
INTEGER(KIND=JPIM), INTENT(OUT) :: KUDATE
INTEGER(KIND=JPIM), INTENT(OUT) :: KUSSSS
INTEGER(KIND=JPIM), INTENT(OUT) :: KSTEP

INTEGER(KIND=JPIM) :: IABORT, INBARI, INC, IREP, ISDAY, ISSSS, IUDATE, IUSSSS
INTEGER(KIND=JPIM) :: IDATEF(22), ILMO(12)

CHARACTER (LEN = 16) :: CLLEC

LOGICAL :: LLEXIST, LLGGEXIST, LLSPEXIST

REAL(KIND=JPRB) :: ZINC

TYPE(TYPE_IOSTREAM) :: YL_IOSTREAM
TYPE(TYPE_IOREQUEST) :: YL_IOREQUEST

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "updcal.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FILEDATE',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

IF (NGRIBFILE==0) THEN

  IF (MYPROC==1) THEN

    IF (.NOT.(PRESENT(KUNIT))) THEN
      CALL ABOR1 ('FILEDATE : KUNIT IS REQUIRED FOR FA FILE')
    ENDIF
  ! Information from FA files

    INQUIRE(FILE=CDFILESH,EXIST=LLEXIST)
    IF (LLEXIST) THEN
      CLLEC='CADRE LECTURE   '
      INBARI=0
      CALL FAITOU(IREP,KUNIT,.TRUE.,CDFILESH,'OLD',.TRUE.,&
       & .TRUE.,1,1,INBARI,CLLEC)
      CALL LFIMST(IREP,KUNIT,.FALSE.)
      CALL FADIEX(IREP,KUNIT,IDATEF)
      CALL FAIRME(IREP,KUNIT,'UNKNOWN')
      ISSSS = IDATEF (JD_SEM)+IDATEF (JD_SET)
      ISDAY=3600*24
      KUSSSS=MOD(ISSSS,ISDAY)
      ZINC=REAL(ISSSS,JPRB)/REAL(ISDAY,JPRB)
      INC=INT(ZINC)
      IF (INC /= 0) THEN
        CALL UPDCAL(IDATEF(JD_DAY),IDATEF(JD_MON),IDATEF(JD_YEA),INC,&
         & IDATEF(JD_DAY),IDATEF(JD_MON),IDATEF(JD_YEA),ILMO,NULOUT)  
      ENDIF
      KUDATE=IDATEF(JD_YEA)*10000+IDATEF(JD_MON)*100+IDATEF(JD_DAY)
    ELSE
      WRITE(NULOUT,*) 'FILEDATE : INPUT FILE NOT FOUND : ',CDFILESH
      CALL ABOR1 ('FILEDATE : INPUT FILE NOT FOUND')
    ENDIF

  ENDIF ! MYPROC

  CALL MPL_BROADCAST (KUDATE, KTAG=0, KROOT=1, CDSTRING='FILEDATE:')
  CALL MPL_BROADCAST (KUSSSS, KTAG=1, KROOT=1, CDSTRING='FILEDATE:')

  KSTEP=HUGE(1) ! undefined for now

  WRITE(UNIT=NULOUT,FMT='('' FILEDATE RETURNS : KUDATE = '',I8,'' KUSSSS = '',I6)') KUDATE, KUSSSS  

ELSE

! Information from GRIB files

! Information on spectral data          
  INQUIRE(FILE=CDFILESH,EXIST=LLSPEXIST)
  IF (LLSPEXIST) THEN
    CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',TRIM(CDFILESH),CDMODE='r',KIOMASTER=1)
    CALL SETUP_IOREQUEST(YL_IOREQUEST,'SPECTRAL_FIELDS',LDGRIB=.TRUE.,&
     & LDINTONLY=.TRUE.,KCHUNKSIZE=1)
    CALL IO_INQUIRE(YL_IOSTREAM,YL_IOREQUEST,&
     & KDATE=IUDATE,KTIME=IUSSSS,KSTEP=KSTEP)
    CALL CLOSE_IOREQUEST(YL_IOREQUEST)
    CALL CLOSE_IOSTREAM(YL_IOSTREAM)
    KUDATE=IUDATE
    KUSSSS=IUSSSS
  ENDIF

  ! Information on gridpoint data         

  INQUIRE(FILE=CDFILEGG,EXIST=LLGGEXIST)
  IF (LLGGEXIST) THEN
    CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',TRIM(CDFILEGG),CDMODE='r',KIOMASTER=1)
    CALL SETUP_IOREQUEST(YL_IOREQUEST,'GRIDPOINT_FIELDS',LDGRIB=.TRUE.,&
    & LDINTONLY=.TRUE.,KCHUNKSIZE=1)
    CALL IO_INQUIRE(YL_IOSTREAM,YL_IOREQUEST,&
    & KDATE=IUDATE,KTIME=IUSSSS,KSTEP=KSTEP)
    CALL CLOSE_IOREQUEST(YL_IOREQUEST)
    CALL CLOSE_IOSTREAM(YL_IOSTREAM)
  ENDIF

  ! Cross-check information of files         
  IF (LLSPEXIST.AND.LLGGEXIST) THEN
    IABORT=0
    IF (KUDATE /= IUDATE) THEN
      WRITE(NULOUT,*) ' NOT THE SAME DATE !'
      WRITE(NULOUT,*) ' IN SP FILE : ',KUDATE
      WRITE(NULOUT,*) ' IN GG FILE : ',IUDATE
      IABORT=1 
    ENDIF
    IF (KUSSSS /= IUSSSS) THEN
      WRITE(NULOUT,*) ' NOT THE SAME TIME !'
      WRITE(NULOUT,*) ' IN SP FILE : ', KUSSSS
      WRITE(NULOUT,*) ' IN GG FILE : ', IUSSSS
      IABORT=1
    ENDIF
    IF (IABORT == 1) THEN
      CALL ABOR1('FILEDATE: ABOR1 CALLED')
    ENDIF
  ELSEIF (.NOT.(LLSPEXIST.AND.LLGGEXIST)) THEN
    WRITE(NULOUT,*) ' >>> NO INPUT FILE AT ALL !'
    CALL ABOR1('FILEDATE: ABOR1 CALLED')
  ENDIF

  WRITE(UNIT=NULOUT,FMT='('' FILEDATE RETURNS : KUDATE = '',I8,'' KUSSSS = '',I6, '' KSTEP = '',I6)') &
   & KUDATE, KUSSSS, KSTEP

ENDIF ! NGRIBFILE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FILEDATE',1,ZHOOK_HANDLE)
END SUBROUTINE FILEDATE
