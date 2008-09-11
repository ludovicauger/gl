SUBROUTINE SUGRIDADM(LDFIRST,KFILE,KDEB,KFIN)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT   ,NINMSH   ,NINISH   ,NFGISH   ,&
 & NPPPSH   ,NBIAS    ,NTIDE    ,NULTRAJHR
USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG   ,NDLON    ,&
 & NFLEVG   ,NSMAX    ,NDGUXG   ,NDLUXG  ,NPROMA   ,NDGENL   ,NDGSAL
USE SURFACE_FIELDS, ONLY : &
 & SP_SB, YSP_SBD, YSP_SB, SP_SG, YSP_SGD, YSP_SG, &
 & SP_RR, YSP_RRD, YSP_RR, SD_WS, YSD_WSD, YSD_WS, &
 & SD_WW, YSD_WWD, YSD_WW, &
 & SP_EP, YSP_EPD, YSP_EP, SP_X2, YSP_X2D, YSP_X2, &
 & SD_VF, YSD_VFD, YSD_VF, SD_VP, YSD_VPD, YSD_VP, &
 & SP_CI, YSP_CID, YSP_CI, SD_VV, YSD_VVD, YSD_VV, &
 & SD_VA, YSD_VAD, YSD_VA, SD_VC, YSD_VCD, YSD_VC, &
 & SP_CL, YSP_CLD, YSP_CL
USE YOMDPHY  , ONLY : NVCLIS   ,NTOZ2D   ,NTOZ3D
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
USE YOMMCC   , ONLY : LMCC01
USE YOMMP    , ONLY : MYPROC   ,MY_REGION_NS   ,NSTRIN   ,NFRSTLAT ,NLSTLAT, &
 & NONL     ,NPTRFLOFF,MY_REGION_EW
USE YOMOZO   , ONLY : TOZ2DL   ,TOZ3DBL
USE YOMPHY   , ONLY : LOZONE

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
!        M.Hamrud      01-Jul-2006 Revised surface fields
!        A. Alias     : 05-10-10 GMGEC/EAC Modifs
!        P. Marquet   : add *VCLIS for ozone forcing files 
!        M. Deque     : allows NVCLIS=1 with LOZONE=.F.
!        K. Yessad    : read surface trajectory files (LTRAJHR_SURF=T).
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!        R. El Khatib : 26-Feb-2008 Bugfix
!     ------------------------------------------------------------------

IMPLICIT NONE

LOGICAL           ,INTENT(IN)    :: LDFIRST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFILE 
INTEGER(KIND=JPIM)               :: KDEB ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KFIN ! UNDETERMINED INTENT

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZFIELD(NGPTOT,NVCLIS)
REAL(KIND=JPRB) :: ZFIELDBUF(NGPTOTG)
REAL(KIND=JPRB) :: ZGEMU(NDGSAG:NDGENG)
REAL(KIND=JPRB) :: ZREALG(NDLON*(NDGLG+2))
INTEGER(KIND=JPIM) :: IFLD(MAXFIELD)
INTEGER(KIND=JPIM) :: IDATEF(11)
CHARACTER (LEN = 16) ::  CLIDEN,CLLEC
CHARACTER :: CLFNISH*50, CLSUO3*20

INTEGER(KIND=JPIM) :: IAN, IINDEX, IJOUR, ILEN, IMOI, INBARI,&
 & INDEX, INUM, INUMLAT, IREP, IROF, ISSS, IUNTIN, &
 & JC, JGL, JLON, JNUM, JV, IINF, JFLEV, ICH, JROF, IFIELD, &
 & IGP

INTEGER(KIND=JPIM) :: JSTGLO,IEND,IBL,JL 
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

IGP=(YSP_SBD%NLEVS*YSP_SBD%NUMFLDS)+YSP_SGD%NUMFLDS+YSP_RRD%NUMFLDS+ &
 &  (YSP_EPD%NUMFLDS*YSP_EPD%NLEVS)+YSP_X2D%NUMFLDS+YSP_CID%NUMFLDS+ &
 &  YSD_VFD%NUMFLDS+YSD_VPD%NUMFLDS+YSD_VVD%NUMFLDS+YSD_VAD%NUMFLDS+ &
 &  YSD_VCD%NUMFLDS+YSD_WSD%NUMFLDS

! If IGP=0, nothing is done in SUGRIDADM.
IF (IGP > 0) THEN

CALL SUARPIO(1)
CALL FANMSG(0)
INUMLAT=NLSTLAT(MY_REGION_NS)-NFRSTLAT(MY_REGION_NS)+1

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
      WRITE(UNIT=NULOUT,FMT='(''GRIDPOINT DATA TO BE READ FROM FILE '', I3)') &
     & KFILE  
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
    ZFTIME=RTIME(IDATEF(1),IDATEF(2),IDATEF(3),ISSS, RDAY    )
    ZMTIME=RTIME(IAN      ,IMOI     ,IJOUR    ,NSSSSS, RDAY  )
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
        NECHGU=6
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


!*       3.2   SOILB

DO JC=1,YSP_SBD%NLEVS
  DO JV=1,YSP_SBD%NUMFLDS
    INDEX=IINDEX
    IF (YSP_SB%YSB(JV)%CNAME(JC) /= '                ') THEN
      INUM=INUM+1
      IF (INUM <= MAXFIELD) THEN
        IF (NAGDIO(1,INUM) == MYPROC) THEN
          CALL RDGPFA(IUNTIN,YSP_SB%YSB(JV)%CNAME(JC),KDEB,KFIN,INDEX,&
           & ZFIELDBUF,JC,JV,0,'ARPEGE',&
           & 'SOILB',.TRUE.)  
          CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
        ELSE
          CALL DISGRID(INUM,1,NGPTOT,ZFIELDBUF)
        ENDIF
        DO JSTGLO=1,NGPTOT,NPROMA
          IEND = MIN(NPROMA,NGPTOT-JSTGLO+1)
          IBL=(JSTGLO-1)/NPROMA+1
          DO JL=1,IEND
            SP_SB(JL,JC,JV,IBL) =  ZFIELDBUF(JSTGLO+JL-1)
          ENDDO
        ENDDO
      ELSE
        WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
        CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
      ENDIF
    ENDIF
  ENDDO
ENDDO


!*       3.5   SNOWG

DO JV=1,YSP_SGD%NUMFLDS
  INDEX=IINDEX
  IF (YSP_SG%YSG(JV)%CNAME /= '                ') THEN
    INUM=INUM+1
    IF (INUM <= MAXFIELD) THEN
      IF (NAGDIO(1,INUM) == MYPROC) THEN
        IF (JV /= 4) THEN
          LLABORT=.TRUE.
        ELSE
          LLABORT=.FALSE.
        ENDIF
        CALL RDGPFA(IUNTIN,YSP_SG%YSG(JV)%CNAME,KDEB,KFIN,INDEX,&
         & ZFIELDBUF,JV,0,0,'ARPEGE',&
         & 'SNOWG',LLABORT)  
        CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
      ELSE
        CALL DISGRID(INUM,1,NGPTOT,ZFIELDBUF)
      ENDIF
      DO JSTGLO=1,NGPTOT,NPROMA
        IEND = MIN(NPROMA,NGPTOT-JSTGLO+1)
        IBL=(JSTGLO-1)/NPROMA+1
        DO JL=1,IEND
          SP_SG(JL,JV,IBL) = ZFIELDBUF(JSTGLO-1+JL)
        ENDDO
      ENDDO
    ELSE
      WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
      CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
    ENDIF
  ENDIF
ENDDO

!*       3.6   RESVR

DO JV=1,YSP_RRD%NUMFLDS
  INDEX=IINDEX
  IF (YSP_RR%YRR(JV)%CNAME /= '                ') THEN
    INUM=INUM+1
    IF (INUM <= MAXFIELD) THEN
      IF (NAGDIO(1,INUM) == MYPROC) THEN
        CALL RDGPFA(IUNTIN,YSP_RR%YRR(JV)%CNAME,KDEB,KFIN,INDEX,&
         & ZFIELDBUF,JV,0,0,'ARPEGE',&
         & 'RESVR',.TRUE.)  
        CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
      ELSE
        CALL DISGRID(INUM,1,NGPTOT,ZFIELDBUF)
      ENDIF
      DO JSTGLO=1,NGPTOT,NPROMA
        IEND = MIN(NPROMA,NGPTOT-JSTGLO+1)
        IBL=(JSTGLO-1)/NPROMA+1
        DO JL=1,IEND
          SP_RR(JL,JV,IBL) = ZFIELDBUF(JSTGLO-1+JL)
        ENDDO
      ENDDO
    ELSE
      WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
      CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
    ENDIF
  ENDIF
ENDDO

!*       3.7   CLS

DO JV=1,YSP_CLD%NUMFLDS
    INDEX=IINDEX
    IF (YSP_CL%YCL(JV)%CNAME /= '                ') THEN
      INUM=INUM+1
      IF (INUM <= MAXFIELD) THEN
        IF (NAGDIO(1,INUM) == MYPROC) THEN
          CALL RDGPFA(IUNTIN,YSP_CL%YCL(JV)%CNAME,KDEB,KFIN,INDEX,&
           & ZFIELDBUF,JV,0,0,'ARPEGE',&
           & 'RESVR',.TRUE.)
          CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
        ELSE
          CALL DISGRID(INUM,1,NGPTOT,ZFIELDBUF)
        ENDIF
        DO JSTGLO=1,NGPTOT,NPROMA
          IEND = MIN(NPROMA,NGPTOT-JSTGLO+1)
          IBL=(JSTGLO-1)/NPROMA+1
           DO JL=1,IEND
            SP_CL(JL,JV,IBL) = ZFIELDBUF(JSTGLO-1+JL)
          ENDDO
        ENDDO
      ELSE
        WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
        CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
      ENDIF
    ENDIF
ENDDO

!*       3.8   EXTRP

DO JV=1,YSP_EPD%NUMFLDS
  DO JC=1,YSP_EPD%NLEVS
    INDEX=IINDEX
    IF (YSP_EP%YEP(JV)%CNAME(JC) /= '                ') THEN
      INUM=INUM+1
      IF (INUM <= MAXFIELD) THEN
        IF (NAGDIO(1,INUM) == MYPROC) THEN
          CALL RDGPFA(IUNTIN,YSP_EP%YEP(JV)%CNAME(JC),KDEB,KFIN,INDEX,&
           & ZFIELDBUF,JC,JV,0,'ARPEGE',&
           & 'EXTRP',.TRUE.)  
          CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
        ELSE
          CALL DISGRID(INUM,1,NGPTOT,ZFIELDBUF)
        ENDIF
        DO JSTGLO=1,NGPTOT,NPROMA
          IEND = MIN(NPROMA,NGPTOT-JSTGLO+1)
          IBL=(JSTGLO-1)/NPROMA+1
          DO JL=1,IEND
            SP_EP(JL,JC,JV,IBL) =  ZFIELDBUF(JSTGLO-1+JL)
          ENDDO
        ENDDO
      ELSE
        WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
        CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
      ENDIF
    ENDIF
  ENDDO
ENDDO

!*       3.9   XTRP2

DO JV=1,YSP_X2D%NUMFLDS
  INDEX=IINDEX
  IF (YSP_X2%YX2(JV)%CNAME /= '                ') THEN
    INUM=INUM+1
    IF (INUM <= MAXFIELD) THEN
      IF (NAGDIO(1,INUM) == MYPROC) THEN
        IF (NCONF == 701) THEN
          ILEN=0
          LLABORT=.FALSE.
        ELSE
          LLABORT=.TRUE.
        ENDIF
        CALL RDGPFA(IUNTIN,YSP_X2%YX2(JV)%CNAME,KDEB,KFIN,INDEX,&
         & ZFIELDBUF,JV,0,0,'ARPEGE',&
         & 'XTRP2',LLABORT)  
        CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
      ELSE
        CALL DISGRID(INUM,1,NGPTOT,ZFIELDBUF)
      ENDIF
      DO JSTGLO=1,NGPTOT,NPROMA
        IEND = MIN(NPROMA,NGPTOT-JSTGLO+1)
        IBL=(JSTGLO-1)/NPROMA+1
        DO JL=1,IEND
          SP_X2(JL,JV,IBL) = ZFIELDBUF(JSTGLO-1+JL)
        ENDDO
      ENDDO
    ELSE
      WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
      CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
    ENDIF
  ENDIF
ENDDO

!*       3.10  CANRI

DO JV=1,YSP_CID%NUMFLDS
  INDEX=IINDEX
  INUM=INUM+1
  IF (INUM <= MAXFIELD) THEN
    IF (NAGDIO(1,INUM) == MYPROC) THEN
      LLABORT=.FALSE.
      CALL RDGPFA(IUNTIN,YSP_CI%YCI(JV)%CNAME,KDEB,KFIN,INDEX,&
       & ZFIELDBUF,JV,0,0,'ARPEGE',&
       & 'CANRI',LLABORT)  
      IF (JV == 3) THEN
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
    ELSE
      CALL DISGRID(INUM,1,NGPTOT,ZFIELDBUF)
    ENDIF
    DO JSTGLO=1,NGPTOT,NPROMA
      IEND = MIN(NPROMA,NGPTOT-JSTGLO+1)
      IBL=(JSTGLO-1)/NPROMA+1
      DO JL=1,IEND
        SP_CI(JL,JV,IBL) = ZFIELDBUF(JSTGLO-1+JL)
      ENDDO
    ENDDO
  ELSE
    WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
    CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
  ENDIF
ENDDO

!     ------------------------------------------------------------------
!*       4.    READ IN CLIMATOLOGICAL FIELDS.
!              -----------------------------

!*       4.1   VARSF

DO JV=1,YSD_VFD%NUMFLDS
  INDEX=IINDEX
  IF (YSD_VF%YVF(JV)%CNAME /= '                '.AND..NOT.LMCC01) THEN
    INUM=INUM+1
    IF (INUM <= MAXFIELD) THEN
      IF (NAGDIO(1,INUM) == MYPROC) THEN
        CALL RDGPFA(IUNTIN,YSD_VF%YVF(JV)%CNAME,KDEB,KFIN,INDEX,&
         & ZFIELDBUF,JV,0,0,'ARPEGE',&
         & 'VARSF',.TRUE.)  
        CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
      ELSE
        CALL DISGRID(INUM,1,NGPTOT,ZFIELDBUF)
      ENDIF
      DO JSTGLO=1,NGPTOT,NPROMA
        IEND = MIN(NPROMA,NGPTOT-JSTGLO+1)
        IBL=(JSTGLO-1)/NPROMA+1
        DO JL=1,IEND
          SD_VF(JL,JV,IBL) = ZFIELDBUF(JSTGLO-1+JL)
        ENDDO
      ENDDO
    ELSE
      WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
      CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
    ENDIF
  ENDIF
ENDDO

!*       4.2   VCLIP

DO JV=1,YSD_VPD%NUMFLDS
  INDEX=IINDEX
  IF (YSD_VP%YVP(JV)%CNAME /= '                '.AND..NOT.LMCC01) THEN
    INUM=INUM+1
    IF (INUM <= MAXFIELD) THEN
      IF (NAGDIO(1,INUM) == MYPROC) THEN
        CALL RDGPFA(IUNTIN,YSD_VP%YVP(JV)%CNAME,KDEB,KFIN,INDEX,&
         & ZFIELDBUF,JV,0,0,'ARPEGE',&
         & 'VCLIP',.TRUE.)  
        CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
      ELSE
        CALL DISGRID(INUM,1,NGPTOT,ZFIELDBUF)
      ENDIF
      DO JSTGLO=1,NGPTOT,NPROMA
        IEND = MIN(NPROMA,NGPTOT-JSTGLO+1)
        IBL=(JSTGLO-1)/NPROMA+1
        DO JL=1,IEND
          SD_VP(JL,JV,IBL) = ZFIELDBUF(JSTGLO-1+JL)
        ENDDO
      ENDDO
    ELSE
      WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
      CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
    ENDIF
  ENDIF
ENDDO

!*       4.3   VCLIV

DO JV=1,YSD_VVD%NUMFLDS
  INDEX=IINDEX
  IF (YSD_VV%YVV(JV)%CNAME /= '                '.AND..NOT.LMCC01) THEN
    INUM=INUM+1
    IF (INUM <= MAXFIELD) THEN
      IF (NAGDIO(1,INUM) == MYPROC) THEN
        CALL RDGPFA(IUNTIN,YSD_VV%YVV(JV)%CNAME,KDEB,KFIN,INDEX,&
         & ZFIELDBUF,JV,0,0,'ARPEGE',&
         & 'VCLIV',.TRUE.)  
        CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
      ELSE
        CALL DISGRID(INUM,1,NGPTOT,ZFIELDBUF)
      ENDIF
      DO JSTGLO=1,NGPTOT,NPROMA
        IEND = MIN(NPROMA,NGPTOT-JSTGLO+1)
        IBL=(JSTGLO-1)/NPROMA+1
        DO JL=1,IEND
          SD_VV(JL,JV,IBL) = ZFIELDBUF(JSTGLO-1+JL)
        ENDDO
      ENDDO
    ELSE
      WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
      CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
    ENDIF
  ENDIF
ENDDO

!*       4.4   VCLIA

DO JV=1,YSD_VAD%NUMFLDS
  INDEX=IINDEX
  IF (YSD_VA%YVA(JV)%CNAME /= '                '.AND..NOT.LMCC01) THEN
    INUM=INUM+1
    IF (INUM <= MAXFIELD) THEN
      IF (NAGDIO(1,INUM) == MYPROC) THEN
        CALL RDGPFA(IUNTIN,YSD_VA%YVA(JV)%CNAME,KDEB,KFIN,INDEX,&
         & ZFIELDBUF,JV,0,0,'ARPEGE',&
         & 'VCLIA',.TRUE.)
        CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
      ELSE
        CALL DISGRID(INUM,1,NGPTOT,ZFIELDBUF)
      ENDIF
      DO JSTGLO=1,NGPTOT,NPROMA
        IEND = MIN(NPROMA,NGPTOT-JSTGLO+1)
        IBL=(JSTGLO-1)/NPROMA+1
        DO JL=1,IEND
          SD_VA(JL,JV,IBL) = ZFIELDBUF(JSTGLO-1+JL)
        ENDDO
      ENDDO
    ELSE
      WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
      CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
    ENDIF
  ENDIF
ENDDO

!*       4.5   VO3ABC

DO JV=1,YSD_VCD%NUMFLDS
  INDEX=IINDEX
  IF (YSD_VC%YVC(JV)%CNAME /= '                ') THEN
    INUM=INUM+1
    IF (INUM <= MAXFIELD) THEN
      IF (NAGDIO(1,INUM) == MYPROC) THEN
        CALL RDGPFA(IUNTIN,YSD_VC%YVC(JV)%CNAME,KDEB,KFIN,INDEX,&
         & ZFIELDBUF,JV,0,0,'ARPEGE',&
         & 'VO3ABC',LLABORT)  
        CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
      ELSE
        CALL DISGRID(INUM,1,NGPTOT,ZFIELDBUF)
      ENDIF
      DO JSTGLO=1,NGPTOT,NPROMA
        IEND = MIN(NPROMA,NGPTOT-JSTGLO+1)
        IBL=(JSTGLO-1)/NPROMA+1
        DO JL=1,IEND
          SD_VC(JL,JV,IBL) = ZFIELDBUF(JSTGLO-1+JL)
        ENDDO
      ENDDO
    ELSE
      WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
      CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
    ENDIF
  ENDIF
ENDDO

!*       4.6   WAVES

DO JV=1,YSD_WSD%NUMFLDS
  INDEX=IINDEX
  IF (YSD_WS%YWS(JV)%CNAME /= '                ') THEN
    INUM=INUM+1
    IF (INUM <= MAXFIELD) THEN
      IF (NAGDIO(1,INUM) == MYPROC) THEN
        CALL RDGPFA(IUNTIN,YSD_WS%YWS(JV)%CNAME,KDEB,KFIN,INDEX,&
         & ZFIELDBUF,JV,0,0,'ARPEGE',&
         & 'WAVESS',.TRUE.)  
        CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
      ELSE
        CALL DISGRID(INUM,1,NGPTOT,ZFIELDBUF)
      ENDIF
      DO JSTGLO=1,NGPTOT,NPROMA
        IEND = MIN(NPROMA,NGPTOT-JSTGLO+1)
        IBL=(JSTGLO-1)/NPROMA+1
        DO JL=1,IEND
          SD_WS(JL,JV,IBL) =  ZFIELDBUF(JSTGLO-1+JL)
        ENDDO
      ENDDO
    ELSE
      WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
      CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
    ENDIF
  ENDIF
ENDDO

DO JV=1,YSD_WWD%NUMFLDS
  INDEX=IINDEX
  IF (YSD_WW%YWW(JV)%CNAME /= '                ') THEN
    INUM=INUM+1
    IF (INUM <= MAXFIELD) THEN
      IF (NAGDIO(1,INUM) == MYPROC) THEN
        CALL RDGPFA(IUNTIN,YSD_WW%YWW(JV)%CNAME,KDEB,KFIN,INDEX,&
         & ZFIELDBUF,JV,0,0,'ARPEGE',&
         & 'WAVESW',.TRUE.)  
        CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
      ELSE
        CALL DISGRID(INUM,1,NGPTOT,ZFIELDBUF)
      ENDIF
      DO JSTGLO=1,NGPTOT,NPROMA
        IEND = MIN(NPROMA,NGPTOT-JSTGLO+1)
        IBL=(JSTGLO-1)/NPROMA+1
        DO JL=1,IEND
          SD_WW(JL,JV,IBL) =  ZFIELDBUF(JSTGLO-1+JL)
        ENDDO
      ENDDO
    ELSE
      WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
      CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
    ENDIF
  ENDIF
ENDDO


!     ------------------------------------------------------------------
!*       5.    VCLIS : OZONE COEFFICIENTS  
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
    IF (.NOT.ALLOCATED(TOZ3DBL)) THEN
      ALLOCATE(TOZ3DBL(NGPTOT,NFLEVG*NVCLIS*NTOZ3D))
      WRITE(NULOUT,9990) 'TOZ3DBL  ',SIZE(TOZ3DBL),SHAPE(TOZ3DBL)
    ENDIF
  ENDIF

  !* Open 2D files if they are not allocated 
  IF (NVCLIS*NTOZ2D > 0) THEN
    IF (.NOT.ALLOCATED(TOZ2DL)) THEN
      ALLOCATE(TOZ2DL(NDGSAL:NDGENL,NFLEVG*NVCLIS*NTOZ2D))
      WRITE(NULOUT,9990) 'TOZ2DL   ',SIZE(TOZ2DL),SHAPE(TOZ2DL)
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
      IF (INUM > MAXFIELD) THEN
        WRITE(NULOUT,*) ' IN SUGRIDADM : INUM > MAXFIELD ! ', INUM,MAXFIELD 
        CALL ABOR1           ('SUGRIDADM : INUM > MAXFIELD')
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
          TOZ3DBL(JROF,ICH)=ZFIELD(JROF,JV)
        ENDDO
        ZMIN=TOZ3DBL(1,ICH)
        ZMAX=TOZ3DBL(1,ICH)
        ZMOY=0.0_JPRB
        DO JROF=1,NGPTOT
          ZMOY=ZMOY+TOZ3DBL(JROF,ICH)/REAL(NGPTOT)
          ZMIN=MIN(ZMIN,TOZ3DBL(JROF,ICH))
          ZMAX=MAX(ZMAX,TOZ3DBL(JROF,ICH))
        ENDDO
        WRITE(NULOUT,'('' OZONE-3D A'',I1,'' LEVEL '',I3,&
         & '' MIN/MOY/MAX : '', 3(1x,E12.5) )') &
         & JV,JFLEV,ZMIN,ZMOY,ZMAX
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
          TOZ2DL(JGL,ICH)=ZFIELD(IROF,JV)
          IROF=IROF+NONL(NPTRFLOFF+JGL,MY_REGION_EW)
        ENDDO
        ZMIN=TOZ2DL(1,ICH)
        ZMAX=TOZ2DL(1,ICH)
        ZMOY=0.0_JPRB
        DO JROF=1,INUMLAT
          ZMOY=ZMOY+TOZ2DL(JROF,ICH)/real(inumlat)
          ZMIN=MIN(ZMIN,TOZ2DL(JROF,ICH))
          ZMAX=MAX(ZMAX,TOZ2DL(JROF,ICH))
        ENDDO
        WRITE(NULOUT,'('' OZONE-2D A'',I1,'' LEVEL '',I3,&
         & '' MIN/MOY/MAX : '', 3(1x,E12.5) )') &
         & JV,JFLEV, ZMIN,ZMOY,ZMAX  
      ENDIF
    ENDDO   ! JV=1,NVCLIS
  ENDDO   ! JFLEV=1,NFLEVG
ENDIF   ! LOZONE=.T.

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     ------------------------------------------------------------------
!*       6.    CLOSE FILE.
!              ----------

IF (MYPROC <= NSTRIN) THEN
  CALL FAIRME(IREP,IUNTIN,'UNKNOWN')
ENDIF

ENDIF ! Test on IGP

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUGRIDADM',1,ZHOOK_HANDLE)
END SUBROUTINE SUGRIDADM
