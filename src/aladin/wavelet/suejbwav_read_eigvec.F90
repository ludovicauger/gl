SUBROUTINE SUEJBWAV_READ_EIGVEC
! Purpose :
! ---------
!   Copy  Jb matrices to all processors 

! Interface :
! -----------

! Externals :
! -----------
!   MPL_BROADCAST

! Method :
! --------
! IOMASTER reads the data from file
! which is then distributed to all processors

! Reference :
! -----------
!   Alex Deckmyn & Loik Berre : complex wavelets for B.E.C.

! Author :
! --------
!   Alex Deckmyn    RMIB

! Modifications:
! --------------
!   29-Sep-2008     Original

! End Modifications
!------------------------------------------------------------------

USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMMP    , ONLY : MYPROC
USE YEMWAVELET , ONLY :  NWAVBLOCKS, WAV_B_EIGVEC
USE YOMCT0,    ONLY : NPROC
USE YOMDIM,    ONLY : NFLEVG
USE MPL_MODULE,ONLY : MPL_BROADCAST
USE YOMLUN   , ONLY : NULOUT, NULTMP

!------------------------------------------------------------------

IMPLICIT NONE
         
INTEGER(KIND=JPIM)    :: JJ,JK,JZ,JN,JPOS,JSECLEN, I1,I2
INTEGER(KIND=JPIM) :: IOMASTER
INTEGER(KIND=JPIM) :: ITAG, IBBUFLEN
CHARACTER :: CLID*10,CLCOM*70,CLFILE*30

INTEGER(KIND=JPIM) :: ICHKWD, IDATE, &
  & INBMAT, INBSET, IORIG, IPAR1, IPAR2, ISETDIST, &
  & ITIME, ITYPDI1, ITYPDI2, ITYPMAT, IWEIGHT, IDIM1, IDIM2, ILENDEF 
REAL(KIND=JPRB)   :: ZHEADER(4), ZINFO(17)
REAL(KIND=JPRB),ALLOCATABLE :: ZBBUFF(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------

#include "abor1.intfb.h"

!------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEJBWAV_READ_EIGVEC',0,ZHOOK_HANDLE)
!------------------------------------------------------------------

CLFILE='ejbwav_eigvec.cv'
WRITE(NULOUT,*) '------> SUEJBWAV_READ_EIGVEC'

IOMASTER=1
! 1. IOMASTER reads the data
! --------------------------

IF (MYPROC==IOMASTER) THEN

! The file header
  WRITE(NULOUT,*) '----------> read file ',CLFILE
  OPEN  (NULTMP,FILE=CLFILE,FORM='unformatted')
  READ  (NULTMP) CLID
  IF (CLID(1:8)/='ALADWAV1') CALL ABOR1('Bad Jb ID in GSA file')
  READ  (NULTMP) CLCOM
  WRITE(NULOUT,*) '           Description : ',CLCOM
  READ  (NULTMP) IORIG,IDATE,ITIME,INBSET
  WRITE(NULOUT,*) '           Center=',IORIG,' Date=',IDATE,' Time=',ITIME
! first matrix set is descriptive
! we drop that for the moment, until I decide what should be in it
!   READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
!   READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
  READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
  READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
  READ(NULTMP)
  READ(NULTMP)
  READ(NULTMP) ZINFO,ICHKWD
  IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word 0')

! GSA set 2: vorticity

  READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
  READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
  IF(IPAR1/=4) CALL ABOR1('Not vor in GSA set 2')
  READ(NULTMP)
  READ(NULTMP)
  DO JN=1,NWAVBLOCKS
    DO JZ=1,4
      READ(NULTMP) ZHEADER
      I1=INT(ZHEADER(1))
      I2=INT(ZHEADER(2))
      READ(NULTMP) ((WAV_B_EIGVEC%vor(JJ,JK,I1,I2),JK=1,NFLEVG),JJ=1,NFLEVG),ICHKWD
      IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word 1')
    ENDDO
  ENDDO

! GSA set 3 : unbalanced div 

  READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
  READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
  IF(IPAR1/=12) CALL ABOR1('Not unbal div in GSA set 3')
  READ(NULTMP)
  READ(NULTMP)
  DO JN=1,NWAVBLOCKS
    DO JZ=1,4
      READ(NULTMP) ZHEADER
      I1=INT(ZHEADER(1))
      I2=INT(ZHEADER(2))
      READ(NULTMP) ((WAV_B_EIGVEC%div(JJ,JK,I1,I2),JK=1,NFLEVG),JJ=1,NFLEVG),ICHKWD
      IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word 1')
    ENDDO
  ENDDO

! GSA set 4 : unbalanced q
  READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
  READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
  IF(IPAR1/=17) CALL ABOR1('Not unbal q in GSA set 4')
  READ(NULTMP)
  READ(NULTMP)
  DO JN=1,NWAVBLOCKS
    DO JZ=1,4
      READ(NULTMP) ZHEADER
      I1=INT(ZHEADER(1))
      I2=INT(ZHEADER(2))
      READ(NULTMP) ((WAV_B_EIGVEC%hum(JJ,JK,I1,I2),JK=1,NFLEVG),JJ=1,NFLEVG),ICHKWD
      IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word 1')
    ENDDO
  ENDDO

! GSA set 5 : unbalanced T,lnps
  READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
  READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
  IF(IPAR1/=14) CALL ABOR1('Not unbal T,lnps in GSA set 5')
  READ(NULTMP)
  READ(NULTMP)
  DO JN=1,NWAVBLOCKS
    DO JZ=1,4
      READ(NULTMP) ZHEADER
      I1=INT(ZHEADER(1))
      I2=INT(ZHEADER(2))
      READ(NULTMP) ((WAV_B_EIGVEC%tmpsp(JJ,JK,I1,I2),JK=1,NFLEVG+1),JJ=1,NFLEVG+1),ICHKWD
      IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word 1')
    ENDDO
  ENDDO
  CLOSE(NULTMP)
ENDIF ! IOMASTER

! Fill the send buffer 
IF (NPROC > 1) THEN
  IBBUFLEN=NWAVBLOCKS*4*(3*NFLEVG*NFLEVG + (NFLEVG+1)*(NFLEVG+1))
  ALLOCATE(ZBBUFF(IBBUFLEN))

  IF (MYPROC==IOMASTER) THEN
    JPOS=1
    JSECLEN = 4*NFLEVG*NFLEVG*NWAVBLOCKS
! vorticity
    ZBBUFF(JPOS:(JPOS+JSECLEN-1))=RESHAPE(WAV_B_EIGVEC%vor(:,:,:,:),(/ JSECLEN /) )
    JPOS = JPOS + JSECLEN
! divergence
    ZBBUFF(JPOS:(JPOS+JSECLEN-1))=RESHAPE(WAV_B_EIGVEC%div(:,:,:,:),(/ JSECLEN /) )
    JPOS = JPOS + JSECLEN
! humidity
    ZBBUFF(JPOS:(JPOS+JSECLEN-1))=RESHAPE(WAV_B_EIGVEC%hum(:,:,:,:),(/ JSECLEN /) )
    JPOS = JPOS + JSECLEN
! temperature & surf. pressure
    JSECLEN = 4*(NFLEVG+1)*(NFLEVG+1)*NWAVBLOCKS
    ZBBUFF(JPOS:(JPOS+JSECLEN-1))=RESHAPE(WAV_B_EIGVEC%tmpsp(:,:,:,:),(/ JSECLEN /) )
    JPOS = JPOS + JSECLEN
  ENDIF
! 2. Now broadcast to all processors
! ----------------------------------
  WRITE(NULOUT,*) '------> SUEJBWAV_READ_EIGVEC: broadcasting ',CLFILE
  ITAG=4444
  CALL MPL_BROADCAST(PBUF=ZBBUFF, KROOT=IOMASTER,KTAG=ITAG,CDSTRING='SUEJBWAV_READ_EIGVEC:')

! 3. Now fill the data structures
! -------------------------------

  IF (MYPROC /= IOMASTER) THEN
    JPOS=1
    JSECLEN = 4*NFLEVG*NFLEVG*NWAVBLOCKS 
    WAV_B_EIGVEC%vor(:,:,:,:) = RESHAPE(ZBBUFF(JPOS:(JPOS+JSECLEN-1)),&
            &  (/ NFLEVG, NFLEVG , NWAVBLOCKS , 4 /) )
    JPOS = JPOS + JSECLEN
    WAV_B_EIGVEC%div(:,:,:,:) = RESHAPE(ZBBUFF(JPOS:(JPOS+JSECLEN-1)),&
            & (/ NFLEVG, NFLEVG , NWAVBLOCKS , 4 /) )
    JPOS = JPOS + JSECLEN
    WAV_B_EIGVEC%hum(:,:,:,:) = RESHAPE(ZBBUFF(JPOS:(JPOS+JSECLEN-1)),&
            & (/ NFLEVG, NFLEVG , NWAVBLOCKS , 4 /) )
    JPOS = JPOS + JSECLEN
    JSECLEN = 4*(NFLEVG+1)*(NFLEVG+1)*NWAVBLOCKS
    WAV_B_EIGVEC%tmpsp(:,:,:,:) = RESHAPE(ZBBUFF(JPOS:(JPOS+JSECLEN-1)),&
            & (/ NFLEVG+1, NFLEVG+1 , NWAVBLOCKS , 4 /) )
    JPOS = JPOS + JSECLEN
  ENDIF
  
  DEALLOCATE(ZBBUFF)
ENDIF ! NPROC > 1

WRITE(NULOUT,*) '------> SUEJBWAV_READ_EIGVEC: finished ',CLFILE

!------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEJBWAV_READ_EIGVEC',1,ZHOOK_HANDLE)
END SUBROUTINE SUEJBWAV_READ_EIGVEC
