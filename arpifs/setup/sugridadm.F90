SUBROUTINE SUGRIDADM(LDFIRST,KFILE,KDEB,KFIN,KGP,PFIELD)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT   ,NINMSH   ,NINISH   ,NFGISH   ,&
 & NPPPSH   ,NBIAS    ,NTIDE    ,NULTRAJHR
USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG   ,NDLON    ,&
 & NFLEVG   ,NSMAX    ,NDGUXG   ,NDLUXG  ,NDGENL   ,NDGSAL  
USE YOMDPHY  , ONLY : NVOC     ,NVSO     ,NVEG     ,NVSC     ,&
 & NVSG     ,NVRS     ,NVWV     ,NVXP     ,NVXP2    ,&
 & NCOC     ,NCSS     ,NCSV     ,NCSN     ,NCWV     ,&
 & NCXP     ,NVSF     ,NVCLIP   ,NVCLIV   ,NVCAN    ,&
 & NVO3ABC  ,NVCLIA   ,NVCLIS   ,NTOZ2D   ,NTOZ3D
USE YOMCST   , ONLY : RDAY
USE YOMGEM   , ONLY : NLOENG   ,NMENG    ,VALH     ,VBH      ,&
 & NSTTYP   ,NHTYP    ,NGPTOT   ,NGPTOTG  ,RMUCEN   ,&
 & RLOCEN   ,RSTRET   ,VP00  
USE YOMCT0   , ONLY : LFPART2  ,NCONF    ,NQUAD    ,LELAM    
USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
USE YOMCT1   , ONLY : LRFILAF
USE YOMDAG   , ONLY : NDATGU   ,NRESGU   ,NECHGU   ,NTYPGU
USE YOMOP    , ONLY : CFNISH   ,CFNPL    ,CFNRF    ,CFNGSH   ,&
 & CFNBS    ,CFANS    ,CFNTRAJHR, NAGDIO   ,MAXFIELD  
USE YEMOP    , ONLY : CEFNLSH
USE YOMPHYDS , ONLY : COCEAN   ,CSOILB   ,CVEGET   ,CSNOWC   ,&
 & CSNOWG   ,CRESVR   ,CWAVES   ,CEXTRP   ,CXTRP2   ,&
 & CVARSF   ,CVCLIP   ,CVCLIV   ,NFLDPTP  ,CCANRI   ,&
 & CVO3ABC  ,CVCLIA
USE YOMMCC   , ONLY : LMCC01
USE YOMMP    , ONLY : MYPROC   ,MYSETA   ,NSTRIN   ,NFRSTLAT ,&
 & NLSTLAT  ,NONL     ,NPTRFLOFF,MYSETB
USE YOMOZODM , ONLY : TOZ2DDM  ,TOZ3DBDM
USE YOMPHY , ONLY : LOZONE

!**** *SUGRIDADM*  - Initialize the gridpoint fields from *FA*

!     Purpose.
!     --------
!           Initialize the gridpoint fields of the model from FA.

!**   Interface.
!     ----------
!        *CALL* *SUGRIDADM(...)*

!        Explicit arguments : KFILE - indicator for which file is to be read
!        ------------------           KFILE = 0 the CFNISH file is read
!                                     KFILE = 1 the CFNGSH file is read
!                                     KFILE = 2 the CFNRF  file is read
!                                     KFILE = 5 the CFNPL  file is read
!                                     KFILE = 8 the CFANS  file is read
!                                     KFILE = 50 the CFNTRAJHR  file is read
!                             KDEB  - first latitude to be read from file
!                             KFIN  - last latitude to be read from file
!                             KGP   - dimension for PFIELD
!                             PFIELD - array for fields

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.     RDGPFA - read ARPEGE field
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!        MPP Group *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 96-04-30 (From SUGRIDA)
!                   97-11-15 D. Giard : cleaning
!        Modified : 97-12-02 R. El Khatib (RDGPFA)
!        R. EL Khatib : 98-04-15 Move print out of NFLDPTP to SUPHYDS
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - removal of LRPOLE in YOMCT0 and in 'CALL CHIEN'.
!         - removal of LLPOLE and code under LRPOLE, LLPOLE.
!        D. Giard     : 98-09-07 KFILE=8 for ALADIN
!        D. Giard     : 00-07-11 KFILE=8 as temporary file in finalisation
!        Y. Bouteloup : 02-03-29 xxO3ABC => Climatological ozone profiles
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        P. Marquet   : 02-07-17 add VCLIA for aerosol files
!        A. Alias     : 05-10-10 GMGEC/EAC Modifs
!           P. Marquet   : add *VCLIS for ozone forcing files 
!           M. Deque     : allows NVCLIS=1 with LOZONE=.F.
!        K. Yessad    : read surface trajectory files (LTRAJHR_SURF=T).
!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KGP 
LOGICAL           ,INTENT(IN)    :: LDFIRST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFILE 
INTEGER(KIND=JPIM)               :: KDEB ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KFIN ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PFIELD(NGPTOT,KGP) ! UNDETERMINED INTENT

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZFIELD(NGPTOT,NVCLIS)
REAL(KIND=JPRB) :: ZFIELDBUF(NGPTOTG)
REAL(KIND=JPRB) :: ZGEMU(NDGSAG:NDGENG)
REAL(KIND=JPRB) :: ZREALG(NDLON*(NDGLG+2))
INTEGER(KIND=JPIM) :: IFLD(MAXFIELD)
INTEGER(KIND=JPIM) :: IDATEF(11)
CHARACTER (LEN = 16) ::  CLIDEN,CLLEC
CHARACTER :: CLFNISH*50, CLSUO3*20

INTEGER(KIND=JPIM) :: IAN, IFIELD, IINDEX, IJOUR, ILEN, IMOI, INBARI,&
 & INDEX, INUM, INUMLAT, IREP, IROF, ISSS, IUNTIN, &
 & JC, JGL, JLON, JNUM, JV, IINF, JFLEV, ICH, JROF

LOGICAL :: LLABORT, LLEXIST, LLFICP

REAL(KIND=JPRB) :: ZEPS, ZFTIME, ZMTIME
REAL(KIND=JPRB) :: ZMIN,ZMOY,ZMAX
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "cchien.intfb.h"
#include "chien.intfb.h"
#include "disgrid.intfb.h"
#include "rdgpfa.intfb.h"
#include "suarpio.intfb.h"

!     ------------------------------------------------------------------

#include "fcttim.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUGRIDADM',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------
!*       1.    OPEN AND CHECK FILE AND SEND IT.
!              -------------------------------

CALL SUARPIO(1)
CALL FANMSG(0)
INUMLAT=NLSTLAT(MYSETA)-NFRSTLAT(MYSETA)+1

!*       1.1   OPEN FILE (ONLY for NSTRIN PROCS).

CLLEC='CADRE LECTURE   '

IF (MYPROC <= NSTRIN) THEN

  IF (.NOT.LELAM) THEN

    IF (KFILE == 0) THEN
      IUNTIN = NINISH
      CLFNISH=CFNISH
    ELSEIF (KFILE == 1) THEN
      IUNTIN = NINMSH
      CLFNISH=CFNGSH
    ELSEIF (KFILE == 2) THEN
      IUNTIN = NFGISH
      CLFNISH=CFNRF
    ELSEIF (KFILE == 3) THEN
      IUNTIN = NBIAS
      CLFNISH=CFNBS
    ELSEIF (KFILE == 5) THEN
      IUNTIN = NPPPSH
      CLFNISH=CFNPL
    ELSEIF (KFILE == 8) THEN
      IUNTIN = NTIDE
      CLFNISH=CFANS
    ELSEIF (KFILE == 50) THEN
      IUNTIN = NULTRAJHR
      CLFNISH=CFNTRAJHR
    ELSE
      WRITE(*,'('' SUGRIDF - INVALID ARGUMENT, KFILE='',I3)')KFILE
      CALL ABOR1('SUGRIDADM: ABOR1 CALLED')
    ENDIF

  ELSE   ! LELAM

    IF (LFPART2) THEN
      !  Part 2 of 927
      IUNTIN = NPPPSH
      CLFNISH=CFNPL
    ELSEIF (LDFIRST.AND..NOT.LFPART2) THEN
      WRITE(UNIT=NULOUT,FMT='(A)')&
       & ' GRIDPOINT DATA TO BE READ FROM FILE  ',KFILE  
      !  Initial file
      IF (KFILE == 3) THEN
        !  Finalisation
        IUNTIN = NBIAS
        CLFNISH=CFNBS
      ELSEIF (KFILE == 8) THEN
        !  Surface analysis or finalisation
        IUNTIN = NTIDE
        CLFNISH=CFANS
      ELSEIF (KFILE == 50) THEN
        !  Trajectory for option ltrajhr_surf=true
        IUNTIN = NULTRAJHR
        CLFNISH=CFNTRAJHR
      ELSE
        !  Usual case
        IUNTIN = NINISH
        CLFNISH=CFNISH
      ENDIF
    ELSEIF (.NOT.LFPART2) THEN
      !  Coupling file
      IUNTIN = NINISH
      CLFNISH=CEFNLSH
    ELSE
      WRITE(*,'('' SUGRIDF - INVALID ARGUMENT, KFILE='',I3)')KFILE
      CALL ABOR1('SUGRIDADM: ABOR1 CALLED')
    ENDIF

  ENDIF   ! .NOT.LELAM

!     WAIT UNTIL THE FILE CLFNISH EXIST. This part allows to execute
!     different applications in the same time without waiting that
!     the file CLFNISH exists.

  INQUIRE(FILE=TRIM(CLFNISH),EXIST=LLEXIST)

  IF (KFILE == 5) THEN
    WRITE(UNIT=NULOUT,FMT='(A)')&
     & ' SUGRIDADM: GRIDPOINT PRE-PROCESSED SURFACE DATA TO BE READ FROM FILE  '&
     & ,CLFNISH
  ELSEIF (KFILE == 50) THEN
    WRITE(UNIT=NULOUT,FMT='(A)')&
     & ' SUGRIDADM: GRIDPOINT HR TRAJECTORY TO BE READ FROM FILE  ',CLFNISH
  ELSE
    WRITE(UNIT=NULOUT,FMT='(A)')&
     & ' SUGRIDADM: GRIDPOINT INITIAL DATA TO BE READ FROM FILE  ',CLFNISH  
  ENDIF

  INBARI=0
  CALL FAITOU(IREP,IUNTIN,.TRUE.,CLFNISH,'OLD',.TRUE.,&
   & .TRUE.,1,1,INBARI,CLLEC)  

  CALL LFIMST(IREP,IUNTIN,.FALSE.)
  IF (LRFILAF) THEN
    CALL LFILAF(IREP,IUNTIN,.FALSE.)
  ENDIF

!*    1.2   READ AND TEST SOME FIELD

  ZEPS=1.E-10_JPRB

  LLFICP=.FALSE.
  IF (LELAM) THEN
    IINF=0
    CALL CCHIEN (CLLEC,IUNTIN,IINF)
  ELSE
    CALL CHIEN(CLLEC,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,NDGLG,&
     & NDLON,NLOENG,NMENG,ZGEMU,NHTYP,NFLEVG,VP00,VALH,&
     & VBH,NQUAD,0,NDGSAG,NDGENG,ZEPS,LLFICP,&
     & NULOUT)  
  ENDIF

!*    1.3   READ AND TEST FILE IDENT AND DATE

  CALL FADIES(IREP,IUNTIN,IDATEF)
  CALL FALSIF(IREP,IUNTIN,CLIDEN)
  IMOI=NMM(NINDAT)
  IF (CLIDEN(1:3) == 'CLI') THEN
    WRITE(NULOUT,*)' YOU READ CLIMATOLOGIC FIELDS FOR THE MONTH : ',IDATEF(2)
    WRITE(NULOUT,*) ' MONTH OF THE MODEL : ',IMOI
    IF (IDATEF(2) /= IMOI) THEN
      WRITE(NULOUT,*) ' DIFFERENCE OF DATE BETWEEN FILE AND MODEL'
      CALL ABOR1('SUGRIDADM: ABOR1 CALLED')
    ENDIF
  ELSE
    WRITE(NULOUT,*) 'YOU READ FIELDS OF THE : ',IDATEF(3),' ',&
     & IDATEF(2),' ',IDATEF(1)  
    WRITE(NULOUT,*) ' HOUR AND MINUTE : ',IDATEF(4),'  ',IDATEF(5)
    IF (IDATEF(6) == 1) THEN
      WRITE(NULOUT,*) ' ECHEANCE EN HEURE : ',IDATEF(7)
    ELSEIF (IDATEF(6) == 2) THEN
      WRITE(NULOUT,*) ' ECHEANCE EN JOUR : ',IDATEF(7)
      IDATEF(7)=IDATEF(7)*24
      WRITE(NULOUT,*) ' SOIT EN HEURE : ',IDATEF(7)
    ELSE
      WRITE(NULOUT,*) ' VALEUR NON ADMISE POUR IDATEF(6) : ',IDATEF(6)
      CALL ABOR1('SUGRIDADM: ABOR1 CALLED')
    ENDIF
    IAN=NCCAA(NINDAT)
    IJOUR=NDD(NINDAT)
    WRITE(NULOUT,*) ' DATE OF THE MODEL : ',IJOUR,' ',IMOI,' ',IAN
    WRITE(NULOUT,*) ' SECONDS IN THE DAY :',NSSSSS
    WRITE(NULOUT,*) ' IN HOUR         :',NCTH(NSSSSS)
    ISSS=IDATEF(7)*3600+IDATEF(4)*3600+IDATEF(5)*60
    ZFTIME=RTIME(IDATEF(1),IDATEF(2),IDATEF(3),ISSS          )
    ZMTIME=RTIME(IAN      ,IMOI     ,IJOUR    ,NSSSSS        )
    IF (ZMTIME > ZFTIME+1800.0_JPRB.OR.ZMTIME <= ZFTIME-1800.0_JPRB) THEN
      WRITE(NULOUT,*) ' SUGRIDADM: DATE INCOHERENCE BETWEEN FILE AND MODEL'
      IF (KFILE == 50) THEN
        WRITE(NULOUT,*) ' SUGRIDADM: WARNING (but no ABOR1)'
      ELSE
        CALL ABOR1('SUGRIDADM: ABOR1 CALLED')
      ENDIF
    ENDIF
  ENDIF
  IF (NCONF == 701) THEN
    IF (CLIDEN(1:3) == 'CLI') THEN
      NTYPGU=2
    ELSEIF (CLIDEN(1:3) == 'ARP') THEN
      NTYPGU=3
    ELSEIF (CLIDEN(1:3) == 'EME') THEN
      NTYPGU=4
    ELSEIF (CLIDEN(1:3) == 'CEP') THEN
      NTYPGU=5
    ELSE
      NTYPGU=1
      WRITE(UNIT=NULOUT,FMT='(A45,A16)')&
       & ' TYPE D IDENTIFICATEUR NON PREVU : CLIDEN  : ',&
       & CLIDEN  
    ENDIF
    NDATGU=IDATEF(1)*10000+IDATEF(2)*100+IDATEF(3)
    NRESGU=IDATEF(4)*100+IDATEF(5)
    IF (IDATEF(9) == 10.OR.IDATEF(9) == 0) THEN
      IF (IDATEF(7) == 0) THEN
        WRITE(UNIT=NULOUT,FMT='(A45)')&
         & ' LE GUESS EST UNE ANALYSE NON INITIALISEE    '  
        NECHGU=0
      ELSE
        NECHGU=IDATEF(7)
      ENDIF
    ELSEIF (IDATEF(9) == 1) THEN
      IF (IDATEF(7) /= 0) THEN
        WRITE(UNIT=NULOUT,FMT='(A45)')&
         & ' INCOHERENCE ON A UNE ANALYSE                '  
        CALL ABOR1('SUGRIDADM: ABOR1 CALLED')
      ENDIF
      WRITE(UNIT=NULOUT,FMT='(A45)')&
       & ' LE GUESS EST UNE ANALYSE INITIALISEE        '  
      NECHGU=0
    ELSE
      CALL ABOR1('SUGRIDADM: ABOR1 CALLED')
    ENDIF
  ENDIF
  IF (LLFICP) THEN
    WRITE(NULOUT,FMT='(A)') ' FILE CONTAINS POLES '
  ELSE
    WRITE(NULOUT,FMT='(A)') ' FILE DOES NOT CONTAIN POLES '
  ENDIF
  KDEB=1
  KFIN=NDGLG
  IF (LLFICP) THEN
    IINDEX=NLOENG(1)
  ELSE
    IINDEX=0
  ENDIF

ENDIF   !  MYPROC <= NSTRIN

!     ------------------------------------------------------------------
!*       3.    READ IN PROGNOSTIC FIELDS.
!              -------------------------

INUM=0
IFIELD=0
IFLD=-999

!*       3.1   OCEAN

DO JC=1,NCOC
  DO JV=1,NVOC
    IFIELD=IFIELD+1
    INDEX=IINDEX
    IF (COCEAN(JC,JV) /= '                ') THEN
      INUM=INUM+1
      IF (INUM <= MAXFIELD) THEN
        IFLD(INUM)=IFIELD
        IF (NAGDIO(1,INUM) == MYPROC) THEN
          CALL RDGPFA(IUNTIN,COCEAN(JC,JV),KDEB,KFIN,INDEX,&
           & ZFIELDBUF,JC,JV,NFLDPTP(IFIELD),'ARPEGE',&
           & 'OCEAN',.TRUE.)  
          CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
          PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
        ENDIF
      ELSE
        WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
        CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
      ENDIF
    ENDIF
  ENDDO
ENDDO

!*       3.2   SOILB

DO JC=1,NCSS
  DO JV=1,NVSO
    IFIELD=IFIELD+1
    INDEX=IINDEX
    IF (CSOILB(JC,JV) /= '                ') THEN
      INUM=INUM+1
      IF (INUM <= MAXFIELD) THEN
        IFLD(INUM)=IFIELD
        IF (NAGDIO(1,INUM) == MYPROC) THEN
          CALL RDGPFA(IUNTIN,CSOILB(JC,JV),KDEB,KFIN,INDEX,&
           & ZFIELDBUF,JC,JV,NFLDPTP(IFIELD),'ARPEGE',&
           & 'SOILB',.TRUE.)  
          CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
          PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
        ENDIF
      ELSE
        WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
        CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
      ENDIF
    ENDIF
  ENDDO
ENDDO

!*       3.3   VEGET

DO JC=1,NCSV
  DO JV=1,NVEG
    IFIELD=IFIELD+1
    INDEX=IINDEX
    IF (CVEGET(JC,JV) /= '                ') THEN
      INUM=INUM+1
      IF (INUM <= MAXFIELD) THEN
        IFLD(INUM)=IFIELD
        IF (NAGDIO(1,INUM) == MYPROC) THEN
          CALL RDGPFA(IUNTIN,CVEGET(JC,JV),KDEB,KFIN,INDEX,&
           & ZFIELDBUF,JC,JV,NFLDPTP(IFIELD),'ARPEGE',&
           & 'VEGET',.TRUE.)  
          CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
          PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
        ENDIF
      ELSE
        WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
        CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
      ENDIF
    ENDIF
  ENDDO
ENDDO

!*       3.4   SNOWC

DO JC=1,NCSN
  DO JV=1,NVSC
    IFIELD=IFIELD+1
    INDEX=IINDEX
    IF (CSNOWC(JC,JV) /= '                ') THEN
      INUM=INUM+1
      IF (INUM <= MAXFIELD) THEN
        IFLD(INUM)=IFIELD
        IF (NAGDIO(1,INUM) == MYPROC) THEN
          CALL RDGPFA(IUNTIN,CSNOWC(JC,JV),KDEB,KFIN,INDEX,&
           & ZFIELDBUF,JC,JV,NFLDPTP(IFIELD),'ARPEGE',&
           & 'SNOWC',.TRUE.)  
          CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
          PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
        ENDIF
      ELSE
        WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
        CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
      ENDIF
    ENDIF
  ENDDO
ENDDO

!*       3.5   SNOWG

DO JV=1,NVSG
  IFIELD=IFIELD+1
  INDEX=IINDEX
  IF (CSNOWG(JV) /= '                ') THEN
    INUM=INUM+1
    IF (INUM <= MAXFIELD) THEN
      IFLD(INUM)=IFIELD
      IF (NAGDIO(1,INUM) == MYPROC) THEN
        IF (JV /= 4) THEN
          LLABORT=.TRUE.
        ELSE
          LLABORT=.FALSE.
        ENDIF
        CALL RDGPFA(IUNTIN,CSNOWG(JV),KDEB,KFIN,INDEX,&
         & ZFIELDBUF,JV,0,NFLDPTP(IFIELD),'ARPEGE',&
         & 'SNOWG',LLABORT)  
        CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
        PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
      ENDIF
    ELSE
      WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
      CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
    ENDIF
  ENDIF
ENDDO

!*       3.6   RESVR

DO JV=1,NVRS
  IFIELD=IFIELD+1
  INDEX=IINDEX
  IF (CRESVR(JV) /= '                ') THEN
    INUM=INUM+1
    IF (INUM <= MAXFIELD) THEN
      IFLD(INUM)=IFIELD
      IF (NAGDIO(1,INUM) == MYPROC) THEN
        CALL RDGPFA(IUNTIN,CRESVR(JV),KDEB,KFIN,INDEX,&
         & ZFIELDBUF,JV,0,NFLDPTP(IFIELD),'ARPEGE',&
         & 'RESVR',.TRUE.)  
        CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
        PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
      ENDIF
    ELSE
      WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
      CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
    ENDIF
  ENDIF
ENDDO

!*       3.7   WAVES

DO JC=1,NCWV
  DO JV=1,NVWV
    IFIELD=IFIELD+1
    INDEX=IINDEX
    IF (CWAVES(JC,JV) /= '                ') THEN
      INUM=INUM+1
      IF (INUM <= MAXFIELD) THEN
        IFLD(INUM)=IFIELD
        IF (NAGDIO(1,INUM) == MYPROC) THEN
          CALL RDGPFA(IUNTIN,CWAVES(JC,JV),KDEB,KFIN,INDEX,&
           & ZFIELDBUF,JC,JV,NFLDPTP(IFIELD),'ARPEGE',&
           & 'WAVES',.TRUE.)  
          CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
          PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
        ENDIF
      ELSE
        WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
        CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
      ENDIF
    ENDIF
  ENDDO
ENDDO

!*       3.8   EXTRP

DO JC=1,NCXP
  DO JV=1,NVXP
    IFIELD=IFIELD+1
    INDEX=IINDEX
    IF (CEXTRP(JC,JV) /= '                ') THEN
      INUM=INUM+1
      IF (INUM <= MAXFIELD) THEN
        IFLD(INUM)=IFIELD
        IF (NAGDIO(1,INUM) == MYPROC) THEN
          CALL RDGPFA(IUNTIN,CEXTRP(JC,JV),KDEB,KFIN,INDEX,&
           & ZFIELDBUF,JC,JV,NFLDPTP(IFIELD),'ARPEGE',&
           & 'EXTRP',.TRUE.)  
          CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
          PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
        ENDIF
      ELSE
        WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
        CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
      ENDIF
    ENDIF
  ENDDO
ENDDO

!*       3.9   XTRP2

DO JV=1,NVXP2
  IFIELD=IFIELD+1
  INDEX=IINDEX
  IF (CXTRP2(JV) /= '                ') THEN
    INUM=INUM+1
    IF (INUM <= MAXFIELD) THEN
      IFLD(INUM)=IFIELD
      IF (NAGDIO(1,INUM) == MYPROC) THEN
        IF (NCONF == 701) THEN
          ILEN=0
          LLABORT=.FALSE.
        ELSE
          LLABORT=.TRUE.
        ENDIF
        CALL RDGPFA(IUNTIN,CXTRP2(JV),KDEB,KFIN,INDEX,&
         & ZFIELDBUF,JV,0,NFLDPTP(IFIELD),'ARPEGE',&
         & 'XTRP2',LLABORT)  
        CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
        PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
      ENDIF
    ELSE
      WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
      CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
    ENDIF
  ENDIF
ENDDO

!*       3.10  CANRI

DO JC=1,NVCAN
  IFIELD=IFIELD+1
  INDEX=IINDEX
  INUM=INUM+1
  IF (INUM <= MAXFIELD) THEN
    IFLD(INUM)=IFIELD
    IF (NAGDIO(1,INUM) == MYPROC) THEN
      LLABORT=.FALSE.
      CALL RDGPFA(IUNTIN,CCANRI(JC),KDEB,KFIN,INDEX,&
       & ZFIELDBUF,JC,0,NFLDPTP(IFIELD),'ARPEGE',&
       & 'CANRI',LLABORT)  
      IF (JC == 3) THEN
        ZFIELDBUF(:)=1.0_JPRB
        WRITE(NULOUT,'(''         changed to 1. '')')
        IF (LELAM) THEN
! we won't want to deal with the E-domain ALADIN in CANARI
          IROF=0
          DO JGL=KDEB,NDGUXG
            IROF=IROF+NDLUXG
            DO JLON=NDLUXG+1,NLOENG(JGL)
              IROF=IROF+1
              ZFIELDBUF(IROF)=0.0_JPRB
            ENDDO
          ENDDO
          DO JGL=NDGUXG+1,KFIN
            DO JLON=1,NLOENG(JGL)
              IROF=IROF+1
              ZFIELDBUF(IROF)=0.0_JPRB
            ENDDO
          ENDDO
        ENDIF
      ENDIF
      CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
      PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
    ENDIF
  ELSE
    WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
    CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
  ENDIF
ENDDO

!     ------------------------------------------------------------------
!*       4.    READ IN CLIMATOLOGICAL FIELDS.
!              -----------------------------

!*       4.1   VARSF

DO JV=1,NVSF
  IFIELD=IFIELD+1
  INDEX=IINDEX
  IF (CVARSF(JV) /= '                '.AND..NOT.LMCC01) THEN
    INUM=INUM+1
    IF (INUM <= MAXFIELD) THEN
      IFLD(INUM)=IFIELD
      IF (NAGDIO(1,INUM) == MYPROC) THEN
        CALL RDGPFA(IUNTIN,CVARSF(JV),KDEB,KFIN,INDEX,&
         & ZFIELDBUF,JV,0,NFLDPTP(IFIELD),'ARPEGE',&
         & 'VARSF',.TRUE.)  
        CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
        PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
      ENDIF
    ELSE
      WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
      CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
    ENDIF
  ENDIF
ENDDO

!*       4.2   VCLIP

DO JV=1,NVCLIP
  IFIELD=IFIELD+1
  INDEX=IINDEX
  IF (CVCLIP(JV) /= '                '.AND..NOT.LMCC01) THEN
    INUM=INUM+1
    IF (INUM <= MAXFIELD) THEN
      IFLD(INUM)=IFIELD
      IF (NAGDIO(1,INUM) == MYPROC) THEN
        CALL RDGPFA(IUNTIN,CVCLIP(JV),KDEB,KFIN,INDEX,&
         & ZFIELDBUF,JV,0,NFLDPTP(IFIELD),'ARPEGE',&
         & 'VCLIP',.TRUE.)  
        CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
        PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
      ENDIF
    ELSE
      WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
      CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
    ENDIF
  ENDIF
ENDDO

!*       4.3   VCLIV

DO JV=1,NVCLIV
  IFIELD=IFIELD+1
  INDEX=IINDEX
  IF (CVCLIV(JV) /= '                '.AND..NOT.LMCC01) THEN
    INUM=INUM+1
    IF (INUM <= MAXFIELD) THEN
      IFLD(INUM)=IFIELD
      IF (NAGDIO(1,INUM) == MYPROC) THEN
        CALL RDGPFA(IUNTIN,CVCLIV(JV),KDEB,KFIN,INDEX,&
         & ZFIELDBUF,JV,0,NFLDPTP(IFIELD),'ARPEGE',&
         & 'VCLIV',.TRUE.)  
        CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
        PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
      ENDIF
    ELSE
      WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
      CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
    ENDIF
  ENDIF
ENDDO

!*       4.4   VCLIA

DO JV=1,NVCLIA
  IFIELD=IFIELD+1
  INDEX=IINDEX
  IF (CVCLIA(JV) /= '                '.AND..NOT.LMCC01) THEN
    INUM=INUM+1
    IF (INUM <= MAXFIELD) THEN
      IFLD(INUM)=IFIELD
      IF (NAGDIO(1,INUM) == MYPROC) THEN
        CALL RDGPFA(IUNTIN,CVCLIA(JV),KDEB,KFIN,INDEX,&
         & ZFIELDBUF,JV,0,NFLDPTP(IFIELD),'ARPEGE',&
         & 'VCLIA',.TRUE.)
        CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
        PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
      ENDIF
    ELSE
      WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
      CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
    ENDIF
  ENDIF
ENDDO

!*       4.5   VO3ABC

DO JV=1,NVO3ABC
  IFIELD=IFIELD+1
  INDEX=IINDEX
  IF (CVO3ABC(JV) /= '                ') THEN
    INUM=INUM+1
    IF (INUM <= MAXFIELD) THEN
      IFLD(INUM)=IFIELD
      IF (NAGDIO(1,INUM) == MYPROC) THEN
        CALL RDGPFA(IUNTIN,CVO3ABC(JV),KDEB,KFIN,INDEX,&
         & ZFIELDBUF,JV,0,NFLDPTP(IFIELD),'ARPEGE',&
         & 'VO3ABC',LLABORT)  
        CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
        PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
      ENDIF
    ELSE
      WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
      CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
    ENDIF
  ENDIF
ENDDO

!     ------------------------------------------------------------------
!*       5.    PART FOR RECEIVING THE FIELDS.
!              -----------------------------

DO JNUM=1,INUM
  IF (NAGDIO(1,JNUM) /= MYPROC) THEN
    IFIELD=IFLD(JNUM)
    CALL DISGRID(JNUM,1,NGPTOT,PFIELD(1,IFIELD))
  ENDIF
ENDDO

!     ------------------------------------------------------------------
!*       6.    VCLIS : OZONE COEFFICIENTS  
!              --------------------------

!*             Be carefull : IFIELD is set to zero again, with
!*             the use of ZREALG(NDLON*(NDGLG+2)) and 
!*             ZFIELD(NGPTOT,NVCLIS) as temporary buffers

IF ((LOZONE.OR.(NVCLIS == 1)).AND.(.NOT.LMCC01)) THEN

  !*  There should be 7 coefficients
  IF (NVCLIS /= 7.AND.LOZONE) THEN 
    WRITE(NULOUT,*) ' WRONG NVCLIS (it must be 7) : ', NVCLIS
    CALL ABOR1('SUGRIDADM : ABOR1 CALLED (wrong NVCLIS)')
  ENDIF

  !* Open 3D files if they are not allocated 
  IF (NVCLIS*NTOZ3D > 0) THEN
    IF (.NOT.ALLOCATED(TOZ3DBDM)) THEN
      ALLOCATE(TOZ3DBDM(NGPTOT,NFLEVG*NVCLIS*NTOZ3D))
      WRITE(NULOUT,9990) 'TOZ3DBDM ',SIZE(TOZ3DBDM),SHAPE(TOZ3DBDM)
    ENDIF
  ENDIF

  !* Open 2D files if they are not allocated 
  IF (NVCLIS*NTOZ2D > 0) THEN
    IF (.NOT.ALLOCATED(TOZ2DDM)) THEN
      ALLOCATE(TOZ2DDM(NDGSAL:NDGENL,NFLEVG*NVCLIS*NTOZ2D))
      WRITE(NULOUT,9990) 'TOZ2DDM  ',SIZE(TOZ2DDM),SHAPE(TOZ2DDM)
    ENDIF
  ENDIF

  !* Start the vertical loop for the NFLEVG levels 
  DO JFLEV=1,NFLEVG

    INUM=0
    IFIELD=0
    INDEX=IINDEX+1
    DO JV=1,NVCLIS
      WRITE(UNIT=CLSUO3,FMT='(''OZONE.A'',I1)')JV

      !* Send the data
      IFIELD=IFIELD+1
      INUM=INUM+1
      IF (INUM > KGP) THEN
        WRITE(NULOUT,*) ' DANS SUGRIDADM : INUM > KGP ! ', INUM,KGP 
        CALL ABOR1           ('SUGRIDADM : INUM > KGP')
      ENDIF
      IFLD(INUM)=IFIELD

      IF (MYPROC == NAGDIO(1,INUM)) THEN
        CALL FACILE(IREP,IUNTIN,'S',JFLEV,CLSUO3,ZREALG,.FALSE.)
        ZFIELDBUF=ZREALG(INDEX:NGPTOTG+INDEX-1)
        WRITE(NULOUT,'('' OZONE.A'',I1,'' LEVEL '',I3,&
         & '' RECEIVED FROM ARPEGE FILE'')') IFIELD,JFLEV  
        CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
        ZFIELD(:,IFIELD)=ZFIELDBUF(:NGPTOT)
      ENDIF ! MYPROC == NAGDIO(1,INUM)
    ENDDO ! JV=1,NVCLIS

    !* Receive the data
    DO JNUM=1,INUM
      IF (MYPROC /= NAGDIO(1,JNUM)) THEN
        IFIELD=IFLD(JNUM)
        CALL DISGRID(JNUM,1,NGPTOT,ZFIELD(1,IFIELD))
      ENDIF
    ENDDO

    !* Fills the common (3D or 2D)
    DO JV=1,NVCLIS
      ICH=(JV-1)*NFLEVG+JFLEV

      ! FULL 3D COMMON (Longitude x Latitude x Level)
      IF (NTOZ3D == 1) THEN
        DO JROF=1,NGPTOT
          TOZ3DBDM(JROF,ICH)=ZFIELD(JROF,JV)
        ENDDO
        ZMIN=TOZ3DBDM(1,ICH)
        ZMAX=TOZ3DBDM(1,ICH)
        ZMOY=0.0_JPRB
        do jrof=1,ngptot
          ZMOY=ZMOY+TOZ3DBDM(JROF,ICH)/REAL(NGPTOT)
          ZMIN=MIN(ZMIN,TOZ3DBDM(JROF,ICH))
          ZMAX=MAX(ZMAX,TOZ3DBDM(JROF,ICH))
        enddo
        WRITE(NULOUT,'('' OZONE-3D A'',I1,'' LEVEL '',I3,&
         & '' MIN/MOY/MAX : '', 3(1x,E12.5) )') &
         & JV,JFLEV, zmin,zmoy,zmax  
      ENDIF

      ! THE 2D COMMON (Latitude x Level)
      IF (NTOZ2D == 1) THEN
        IF (NSTTYP /= 1) THEN
          WRITE(NULOUT,&
           & FMT='('' SUGRIDADM ! OZONE INCONSISTENCY : NTOZ2D='',I4 &
           & ,'' NSTTYP='',I4)') NTOZ2D, NSTTYP  
          CALL ABOR1(' SUGRIDADM : ABOR1 CALLED')
        ENDIF
        IROF=1
        DO JGL=1,INUMLAT
          TOZ2DDM(JGL,ICH)=ZFIELD(IROF,JV)
          IROF=IROF+NONL(NPTRFLOFF+JGL,MYSETB)
        ENDDO
        zmin=TOZ2DDM(1,ICH)
        zmax=TOZ2DDM(1,ICH)
        zmoy=0.0_JPRB
        do jrof=1,inumlat
          zmoy=zmoy+TOZ2DDM(JROF,ICH)/real(inumlat)
          zmin=min(zmin,TOZ2DDM(JROF,ICH))
          zmax=max(zmax,TOZ2DDM(JROF,ICH))
        enddo
        WRITE(NULOUT,'('' OZONE-2D A'',I1,'' LEVEL '',I3,&
         & '' MIN/MOY/MAX : '', 3(1x,E12.5) )') &
         & JV,JFLEV, zmin,zmoy,zmax  
      ENDIF
    ENDDO   ! JV=1,NVCLIS
  ENDDO   ! JFLEV=1,NFLEVG
ENDIF   ! LOZONE=.T.

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     ------------------------------------------------------------------
!*       7.    CLOSE FILE.
!              ----------
IF (MYPROC <= NSTRIN) THEN
  CALL FAIRME(IREP,IUNTIN,'UNKNOWN')
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUGRIDADM',1,ZHOOK_HANDLE)
END SUBROUTINE SUGRIDADM
