SUBROUTINE SUGRIDVADM(KDEB,KFIN,KGP,KFIRST,PFIELD)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMDPHY  , ONLY : NVSF     ,NVCLIP   ,NVCLIV   ,NVO3ABC  ,NVCLIA
USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG
USE YOMPHYDS , ONLY : CVARSF   ,CVCLIP   ,CVCLIV   ,CVO3ABC  ,CVCLIA   ,&
 & NFLDPTP
USE YOMOP    , ONLY : NAGDIO   ,MAXFIELD
USE YOMMP    , ONLY : MYPROC   ,NSTRIN

#ifdef DOC

!**** *SUGRIDVADM*  - Initialize the clim. gridpoint fields from *FA*

!     Purpose.
!     --------
!           Initialize the clim. gridpoint fields from *FA*

!**   Interface.
!     ----------
!        *CALL* *SUGRIDVADM(...)*

!        Explicit arguments :
!        ------------------
!        INPUT:
!         KDEB   - first latitude to be read from file
!         KFIN   - last latitude to be read from file
!         KGP    - dimension for PFIELD
!         KFIRST - first field to look for in generic arrays
!        OUTPUT:
!         PFIELD - array for fields

!        Implicit arguments :
!        --------------------
!        See 'USE MODULE' above.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        OPENFA
!        RDGPFA
!        DISGRID
!        FAIRME
!        Is called by SUGRIDF

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*
!        from SUGRCLIADM/SUGRIDVA 

!     Modifications.
!     --------------
!        ORIGINAL : 97-12-03
!        Y. Bouteloup : 02-09-11 xxO3ABC => Climatological ozone profiles
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        P. Marquet   : 02-07-17 add VCLIA for aerosol files
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KGP 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KDEB 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KFIN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIRST 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFIELD(NGPTOT,KGP) 
REAL(KIND=JPRB) :: ZFIELDBUF(NGPTOTG)
INTEGER(KIND=JPIM) :: IDATEF(11), IFLD(MAXFIELD)

INTEGER(KIND=JPIM) :: IFIELD, IFILE, IINDEX, IND, INDEX, INUM, IREP, IUNTIN, JNUM, JV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "disgrid.intfb.h"
#include "openfa.intfb.h"
#include "rdgpfa.intfb.h"
#include "suarpio.intfb.h"

!     ------------------------------------------------------------------
!*       1.    PREPARATIONS.
!              ------------

IF (LHOOK) CALL DR_HOOK('SUGRIDVADM',0,ZHOOK_HANDLE)
CALL SUARPIO(1)

!     ------------------------------------------------------------------
!*       2.    OPEN AND CHECK FILE.
!              -------------------

IF (MYPROC <= NSTRIN) THEN
  IFILE=19
  CALL OPENFA(IFILE,IUNTIN,KDEB,KFIN,IINDEX,IDATEF)
ENDIF

!     ------------------------------------------------------------------
!*       3.    COUNT, THEN POSSIBLY READ & SEND FIELDS TO OTHERS.
!              -------------------------------------------------

INUM=0
IFIELD=KFIRST-1
IND=0

!*       3.1    VARSF

DO JV=1,NVSF
  IFIELD=IFIELD+1
  IND=IND+1
  IF (CVARSF(JV) /= '                ') THEN
    INUM=INUM+1
    IF (INUM <= MAXFIELD) THEN
      IFLD(INUM)=IND
      IF (NAGDIO(1,INUM) == MYPROC) THEN
        INDEX=IINDEX
        CALL RDGPFA(IUNTIN,CVARSF(JV),KDEB,KFIN,INDEX,ZFIELDBUF,&
         & JV,0,NFLDPTP(IFIELD),'CLIMATE','VARSF',&
         & .FALSE.)             
        CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
! for myself (I/O)
        PFIELD(1:NGPTOT,IND)=ZFIELDBUF(1:NGPTOT)
      ENDIF
    ELSE
      WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
      CALL ABOR1('SUGRIDVADM : ABOR1 CALLED')
    ENDIF
  ENDIF
ENDDO

!*       3.2    VCLIP

DO JV=1,NVCLIP
  IFIELD=IFIELD+1
  IND=IND+1
  IF (CVCLIP(JV) /= '                ') THEN
    INUM=INUM+1
    IF (INUM <= MAXFIELD) THEN
      IFLD(INUM)=IND
      IF (NAGDIO(1,INUM) == MYPROC) THEN
        INDEX=IINDEX
        CALL RDGPFA(IUNTIN,CVCLIP(JV),KDEB,KFIN,INDEX,ZFIELDBUF,&
         & JV,0,NFLDPTP(IFIELD),'CLIMATE','VCLIP',&
         & .FALSE.)             
        CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
! for myself (I/O)
        PFIELD(1:NGPTOT,IND)=ZFIELDBUF(1:NGPTOT)
      ENDIF
    ELSE
      WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
      CALL ABOR1('SUGRIDVADM : ABOR1 CALLED')
    ENDIF
  ENDIF
ENDDO

!*       3.3    VCLIV

DO JV=1,NVCLIV
  IFIELD=IFIELD+1
  IND=IND+1
  IF (CVCLIV(JV) /= '                ') THEN
    INUM=INUM+1
    IF (INUM <= MAXFIELD) THEN
      IFLD(INUM)=IND
      IF (NAGDIO(1,INUM) == MYPROC) THEN
        INDEX=IINDEX
        CALL RDGPFA(IUNTIN,CVCLIV(JV),KDEB,KFIN,INDEX,ZFIELDBUF,&
         & JV,0,NFLDPTP(IFIELD),'CLIMATE','VCLIV',&
         & .FALSE.)             
        CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
! for myself (I/O)
        PFIELD(1:NGPTOT,IND)=ZFIELDBUF(1:NGPTOT)
      ENDIF
    ELSE
      WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
      CALL ABOR1('SUGRIDVADM : ABOR1 CALLED')
    ENDIF
  ENDIF
ENDDO

!*       3.4    VCLIA

DO JV=1,NVCLIA
  IFIELD=IFIELD+1
  IND=IND+1
  IF (CVCLIA(JV) /= '                ') THEN
    INUM=INUM+1
    IF (INUM <= MAXFIELD) THEN
      IFLD(INUM)=IND
      IF (NAGDIO(1,INUM) == MYPROC) THEN
        INDEX=IINDEX
        CALL RDGPFA(IUNTIN,CVCLIA(JV),KDEB,KFIN,INDEX,ZFIELDBUF,&
         & JV,0,NFLDPTP(IFIELD),'CLIMATE','VCLIA',.FALSE.)
        CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
! for myself (I/O)
        PFIELD(1:NGPTOT,IND)=ZFIELDBUF(1:NGPTOT)
      ENDIF
    ELSE
      WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
      CALL ABOR1('SUGRIDVADM : ABOR1 CALLED')
    ENDIF
  ENDIF
ENDDO

!*       3.5    VO3ABC

DO JV=1,NVO3ABC
  IFIELD=IFIELD+1
  IND=IND+1
  IF (CVO3ABC(JV) /= '                ') THEN
    INUM=INUM+1
    IF (INUM <= MAXFIELD) THEN
      IFLD(INUM)=IND
      IF (NAGDIO(1,INUM) == MYPROC) THEN
        INDEX=IINDEX
        CALL RDGPFA(IUNTIN,CVO3ABC(JV),KDEB,KFIN,INDEX,ZFIELDBUF,&
         & JV,0,NFLDPTP(IFIELD),'CLIMATE','VO3ABC',&
         & .FALSE.)             
        CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
! for myself (I/O)
        PFIELD(1:NGPTOT,IND)=ZFIELDBUF(1:NGPTOT)
      ENDIF
    ELSE
      WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
      CALL ABOR1('SUGRIDVADM : ABOR1 CALLED')
    ENDIF
  ENDIF
ENDDO

!     ------------------------------------------------------------------
!*       4.    CLOSE FILE.
!              ----------

IF (MYPROC <= NSTRIN) THEN
  CALL FAIRME(IREP,IUNTIN,'UNKNOWN')
ENDIF

!     ------------------------------------------------------------------
!*       5.    RECEIVE FIELDS.
!              --------------

DO JNUM=1,INUM
  IF (NAGDIO(1,JNUM) /= MYPROC) THEN
    IFIELD=IFLD(JNUM)
    CALL DISGRID(JNUM,1,NGPTOT,PFIELD(1,IFIELD))
  ENDIF
ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUGRIDVADM',1,ZHOOK_HANDLE)
END SUBROUTINE SUGRIDVADM
