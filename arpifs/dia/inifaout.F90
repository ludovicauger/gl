SUBROUTINE INIFAOUT(CDCONF,CDINC4,KUNIT,LDISIOPROC,LDISWRPROC)

!**** *INIFAOUT*  - Program to write ARPEGE files

!     Purpose.
!     --------
!           WRITE an ARPEGE file

!        Explicit arguments :
!        --------------------
!     Externals.
!     ----------

!         FAITOU
!         FANDAR    (see manipulation de Fichier ARPEGE)

!     Author.
!     -------
!      MPP Group *METEO-FRANCE*
!      Original : 96-01-01

!     Modifications.
!     --------------
!      R. El Khatib : 01-03-16 IDATEF(10)=time of previous event
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib : 05-02-21 specific frequency array to reset instantaneous fluxes
!      R. El Khatib : 23-Oct-2008 use suofname
!      R. El Khatib : 15-Sep-2008 I/O savings
!      P. Marguinaud: 18-May-2010 Use one file / NSTROUT proc (NDISTIO(1)==1)
!      P. Marguinaud: 05-Jul-2011 SURFEX FA output file (.sfx)
!      R. El Khatib : 10-Aug-2011 NIOLEVG management + enable pre-existence of
!                     output file
!      R. El Khatib : 01-Feb-2012 Extend I/O processors up to NPRTRV*NSTROUT when NDISTIO(1)/=0
!      P. Marguinaud: 20-04-2012 Add a call to FANDAT for FANOUVed luns + refactor
!                                code to get output parameters without actually opening the 
!                                file
!      P. Marguinaud: 11-09-2012 Use INIFAOUTINFO 
!      P. Marguinaud: Fix uninitialized variable
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT, NTRJSH, NSCRTCH
USE YOMOPH   , ONLY : CNMCA    ,VALHIO, VBHIO
USE YOMDIM   , ONLY : YRDIM
USE YOMCT0   , ONLY : LELAM    ,NQUAD  
USE YOMDIMV  , ONLY : YRDIMV
USE YOMGEM   , ONLY : YRGEM
USE YOMVERT  , ONLY : YRVAB
USE YOMCST   , ONLY : RDAY

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1),  INTENT(IN)            :: CDCONF 
CHARACTER(LEN=4),  INTENT(OUT), OPTIONAL :: CDINC4
INTEGER(KIND=JPIM),INTENT(OUT), OPTIONAL :: KUNIT
LOGICAL,           INTENT(OUT), OPTIONAL :: LDISIOPROC
LOGICAL,           INTENT(OUT), OPTIONAL :: LDISWRPROC

!     ------------------------------------------------------------------

CHARACTER(LEN=214) :: CLFCFIC
CHARACTER(LEN=220) :: CLFIC
CHARACTER(LEN=16) :: CLSCRTCH
CHARACTER(LEN=16) :: CLLEC

INTEGER(KIND=JPIM) :: IDATEF(11)

INTEGER(KIND=JPIM) :: INBARI, INBARP, INIMES, IREP
INTEGER(KIND=JPIM) :: ISSS, ISSSP, ITEST, IPPDATE(11)
LOGICAL :: LLEXIST, LLFICP 
LOGICAL :: LLISIOPROC   ! Proc will compress data
LOGICAL :: LLISWRPROC   ! Proc will write data
REAL(KIND=JPRB) :: ZEPS, ZFTIME, ZMTIME, ZGEMU(YRDIM%NDGSAG:YRDIM%NDGENG)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "chien.h"

#include "cchien.intfb.h"
#include "inifaoutinfo.intfb.h"

#include "fcttim.func.h"

!     ------------------------------------------------------------------
ASSOCIATE(NIOLEVG=>YRDIMV%NIOLEVG, &
 & NDLON=>YRDIM%NDLON, NDGLG=>YRDIM%NDGLG, NSMAX=>YRDIM%NSMAX, &
 & NDGSAG=>YRDIM%NDGSAG, NDGENG=>YRDIM%NDGENG, &
 & RMUCEN=>YRGEM%RMUCEN, RLOCEN=>YRGEM%RLOCEN, NLOENG=>YRGEM%NLOENG, &
 & NSTTYP=>YRGEM%NSTTYP, NHTYP=>YRGEM%NHTYP, RSTRET=>YRGEM%RSTRET, &
 & NMENG=>YRGEM%NMENG)
IF (LHOOK) CALL DR_HOOK('INIFAOUT',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

IF (PRESENT (CDINC4)) CDINC4=''

CALL INIFAOUTINFO (CDCONF, CDINC4=CDINC4, LDISIOPROC=LLISIOPROC, CDFIC=CLFIC,     &
                 & CDFCFIC=CLFCFIC, KDATEF=IPPDATE, KNBARI=INBARI, KNBARP=INBARP, &
                 & KNIMES=INIMES, LDISWRPROC=LLISWRPROC)

IF (PRESENT (LDISIOPROC)) LDISIOPROC = LLISIOPROC
IF (PRESENT (LDISWRPROC)) LDISWRPROC = LLISWRPROC

IF (LLISWRPROC) THEN

!            OPEN FILES & CHECK COHERENCY
!            ----------------------------

  KUNIT=NTRJSH
  INQUIRE(FILE=CLFIC,EXIST=LLEXIST) 

  IF (LLEXIST) THEN
    CLLEC ='CADRE.SORTIE    '
    CALL FAITOU(IREP,KUNIT,.TRUE.,CLFIC,'OLD',&
     & .TRUE.,.TRUE., INIMES,INBARP,INBARI,CLLEC)

    ZEPS=EPSILON(1.0_JPRB)*10000.0_JPRB
    ITEST=0
    IF (LELAM) THEN
      CALL CCHIEN (CLLEC,KUNIT,ITEST)
    ELSE
      CALL CHIEN(CLLEC,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,NDGLG,NDLON,NLOENG, &
       & NMENG,ZGEMU,NHTYP,NIOLEVG,YRVAB%VP00,VALHIO,VBHIO,NQUAD,ITEST,NDGSAG, &
       & NDGENG,ZEPS,LLFICP,NULOUT)  
    ENDIF
  ELSE
    CALL FAITOU(IREP,KUNIT,.TRUE.,CLFIC,'UNKNOWN',&
     & .TRUE.,.TRUE., INIMES,INBARP,INBARI,CNMCA)  
  ENDIF

  CALL LFIMST(IREP,KUNIT,.FALSE.)

  IF (LLEXIST) THEN
    CALL FADIES(IREP,KUNIT,IDATEF)
    WRITE(NULOUT,*) 'YOU READ OUTPUT FIELDS OF THE : ',IDATEF(3),' ',&
         & IDATEF(2),' ',IDATEF(1)  
    WRITE(NULOUT,*) ' HOUR AND MINUTE : ',IDATEF(4),'  ',IDATEF(5)
    IF (IDATEF(6) == 1) THEN
      WRITE(NULOUT,*) ' FORECAST RANGE IN HOURS : ',IDATEF(7)
    ELSEIF (IDATEF(6) == 2) THEN
      WRITE(NULOUT,*) ' FORECAST RANGE IN DAYS : ',IDATEF(7)
      IDATEF(7)=IDATEF(7)*24
      WRITE(NULOUT,*) ' EQUIVALENCE IN DAYS : ',IDATEF(7)
    ELSE
      WRITE(NULOUT,*) ' ERROR IN KDATE(6) : ',IDATEF(6)
      CALL ABOR1('INIFAOUT : ABOR1 CALLED')
    ENDIF
!   Test time range
    ISSS=IDATEF(7)*3600+IDATEF(4)*3600+IDATEF(5)*60
    ISSSP=IPPDATE(7)*3600+IPPDATE(4)*3600+IPPDATE(5)*60
    ZFTIME=RTIME(IDATEF(1),IDATEF(2),IDATEF(3),ISSS,RDAY)
!    ZMTIME=RTIME(IPPDATE(1),IPPDATE(2),IPPDATE(3),ISSSP,RDAY) 
    ZMTIME=RTIME(IPPDATE(1),IPPDATE(2),IPPDATE(3),ISSS,RDAY) 
    IF (ZMTIME > ZFTIME+1800.0_JPRB.OR.ZMTIME <= ZFTIME-1800.0_JPRB) THEN  
      WRITE(NULOUT,*) ' DATE INCOHERENCE BETWEEN OUTPUT FILE AND MODEL'
      WRITE(NULOUT,*) ' DATE OF THE MODEL : ',IPPDATE(3),' ',IPPDATE(2),' ',IPPDATE(1)
!      WRITE(NULOUT,*) ' SECONDS IN THE DAY :',ISSSP
      WRITE(NULOUT,*) ' SECONDS IN THE DAY :',ISSS
!      WRITE(NULOUT,*) ' IN HOUR         :',NCTH(ISSSP)
      WRITE(NULOUT,*) ' IN HOUR         :',NCTH(ISSS)
      CALL ABOR1('INIFAOUT : ABOR1 CALLED')
    ENDIF
  ENDIF

  CALL FANDAR(IREP,KUNIT,IPPDATE)

!  IDENTIFICATEUR DES FICHIERS D EBAUCHES

  IF (LELAM) THEN
    CALL FAUTIF(IREP,KUNIT,'ALD')
  ELSE
    CALL FAUTIF(IREP,KUNIT,'ARP')
  ENDIF

ELSEIF ( LLISIOPROC ) THEN

  KUNIT=NSCRTCH
  CALL FANOUV(IREP,KUNIT,.FALSE.,CLSCRTCH,'NEW',.TRUE.,.TRUE.,1,1,INBARI,CNMCA)
  CALL FANDAT(IREP,KUNIT,IPPDATE)

ELSE

  KUNIT=-9

ENDIF

!-------------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('INIFAOUT',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE INIFAOUT

