SUBROUTINE SUGRIDVADM(KDEB,KFIN,KGP,KFIRST,PFIELD)

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMDPHY  , ONLY : NVSF     ,NVCLIP   ,NVCLIV   ,NVO3ABC
USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG
USE YOMPHYDS , ONLY : CVARSF   ,CVCLIP   ,CVCLIV   ,CVO3ABC   ,NFLDPTP
USE YOMMCC   , ONLY : LMCC01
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
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


INTEGER_M, INTENT(IN) :: KGP,KFIRST
INTEGER_M, INTENT(OUT) :: KDEB,KFIN
REAL_B,INTENT(OUT) :: PFIELD(NGPTOT,KGP)

REAL_B :: ZFIELDBUF(NGPTOTG)
INTEGER_M :: IDATEF(11), IFLD(MAXFIELD)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFIELD, IFILE, IINDEX, IND, INDEX, INUM, IREP, IUNTIN, JNUM, JV


!     ------------------------------------------------------------------
!*       1.    PREPARATIONS.
!              ------------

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
         &JV,0,NFLDPTP(IFIELD),'CLIMATE','VARSF',&
         &.FALSE.)           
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
         &JV,0,NFLDPTP(IFIELD),'CLIMATE','VCLIP',&
         &.FALSE.)           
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
         &JV,0,NFLDPTP(IFIELD),'CLIMATE','VCLIV',&
         &.FALSE.)           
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

!*       3.4    VO3ABC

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
         &JV,0,NFLDPTP(IFIELD),'CLIMATE','VO3ABC',&
         &.FALSE.)           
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
RETURN
END SUBROUTINE SUGRIDVADM
