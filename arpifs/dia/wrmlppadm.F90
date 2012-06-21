SUBROUTINE WRMLPPADM(CDCONF)


#include "tsmbkind.h"

USE YEMSP    , ONLY : SPUB     ,SPVB
USE YOEPHY   , ONLY : LEPHYS
USE YOMCFU   , ONLY : LCUMFU
USE YOMCT0   , ONLY : LCANARI  ,LELAM    ,LFBDAP   ,LNHDYN   ,&
                    & LOBSC1   ,LOUTPUT  ,LRPLANE  ,LSPRT    ,NCONF    ,&
                    & NPRTRW
USE YOMCT1   , ONLY : LRFILAF
USE YOMCT3   , ONLY : NSTEP
USE YOMDIM   , ONLY : LGPUA    ,LSPI     ,LSPL     ,LSPO3    ,LSPQ     ,&
                    & NDLON    ,NFGPUA   ,&
                    & NFLEVG   ,NFLSUR   ,NFPASS   ,NFTHER   ,&
                    & NGPBLKS  ,NPROMA   ,NSEFRE   ,NSPEC2   ,NSPEC2G  ,&
                    & NS3D
USE YOMDPHY  , ONLY : NCOC     ,NCSN     ,NCSS     ,NCSV     ,NCWV     ,&
                    & NCXP     ,NGP      ,NGPP     ,NVCAN    ,NVCLIP   ,&
                    & NVCLIV   ,NVDIAG   ,NVEG     ,NVOC     ,NVRS     ,&
                    & NVSC     ,NVSF     ,NVSG     ,NVSO     ,NVWV     ,&
                    & NVXP     ,NVXP2    ,NVO3ABC
USE YOMDYN   , ONLY : SIDELP   ,SIDPHI   ,SITLAF
USE YOMGC    , ONLY : GM
USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG  ,NSTAGP
USE YOMGPPB  , ONLY : GPPBUF
USE YOMLAP   , ONLY : NVALUE   ,RLAPDI   ,RLAPIN
USE YOMLUN   , ONLY : NTRJSH   ,NULHWF   ,NULOUT
USE YOMMCC   , ONLY : LMCC01
USE YOMMP    , ONLY : MYLEVS   ,MYPROC   ,MYSETV   ,MYSETW   ,NBSETSP  ,&
                    & NONL     ,NPTRFLOFF,NPTRLL   ,NSTA     ,NSTROUT  ,&
                    & NBSETLEV
USE YOMMPG   , ONLY : NPOSSP
USE YOMOP    , ONLY : CFNHWF   ,MAXFIELD ,NAGDIO   ,NASPIO   ,NBGOUT
USE YOMPHY   , ONLY : LMPHYS   ,LSOLV
USE YOMPHYDS , ONLY : CCANRI   ,CEXTRP   ,COCEAN   ,CRESVR   ,CSNOWC   ,&
                    & CSNOWG   ,CSOILB   ,CVARSF   ,CVCLIP   ,CVCLIV   ,&
                    & CVDIAG   ,CVEGET   ,CWAVES   ,CXTRP2   ,NFLDPTP  ,&
                    & CVO3ABC
USE YOMPPC   , ONLY : LRMLP    ,LRSUP
USE YOMSENS  , ONLY : LGRVOL
USE YOMSP    , ONLY : SP5SP    ,SPDIV    ,SPHV     ,SPOR     ,SPSP     ,&
                    & SPSPD    ,SPSV     ,SPSVD    ,SPVOR    ,&
                    & SPT      ,SPQ      ,SPW      ,SPS      ,SPO3
USE YOMVAR   , ONLY : LTWGRA
USE YOMXFU   , ONLY : LXFU
USE YOMAUX   , ONLY : SPVDAUX

#ifdef DOC

!**** *WRMLPP*  - writes out the model level fields to ARPEGE file(s)

!     Purpose.
!     --------
!     Write out the model level fields to ARPEGE file

!**   Interface.
!     ----------
!        *CALL* *WRMLPPADM(CDCONF)

!        Explicit arguments :     CDCONF - configuration of call
!        --------------------

!        Implicit arguments :      The state variables of the model
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Note de travail ARPEGE NR 17

!     Author.
!     -------
!        MPP Group *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original 96-02-05 (From WRMLPP)
!        Modified 98-04-06  R. El Khatib No packing for surface geopotential
!        Modified 98-02-13 R. El Khatib DIWRSPE -> DIWRSPE+SPREORD
!        Modified 98-08-10 by K. YESSAD Removal of LRPOLE option.
!         - removal of argument .FALSE. in 'CALL SPEREE'.
!         - removal of the last argument (.FALSE.) in 'CALL DIWRGRID'.
!        Modified 98-09-07 D. Giard Save grid-point fields - finalisation
!        Modified 98-09-10 C. Fischer Change name of passive tracers
!        Modified 99-07-20 M. Hamrud  Remove options
!        Modified 99-07-06 A. Peuch Add ozone
!        Modified 99-07-19 D. Giard LINITER moved from YOMNMIA to YOMINI
!        Modified 99-07-29 R. El Khatib Fix CFNHWF vs NSTROUT
!        Modified 99-12-28 R. El Khatib Remove poles rows
!        Modified 00-07-11 D. Giard Spectral fields written during finalisation
!        Modified 00-08-01 A. Peuch Name of scalar variables
!        Modified 00-11-04 S. Ivatek-Sahdan Merge with EWRMLPPDM + cleaning
!        Modified 01-03-19 S. Ivatek-Sahdan call DIWRSPE -> call DIWRSPE0 
!        Modified 01-03-21 S. Ivatek-Sahdan Add call WRGRIDUA
!        Modified 01-03-22 S. Ivatek-Sahdan bf of mergeing
!        Modified 01-06-25 J. Masek - rescaling of new NH variables
!        R. El Khatib : 01-08-07 Pruning options + wrspeca
!        Modified 01-10-17 P. Marquet: INUMG instead of IFIELD in ZREALG
!        Modified 02-03-08 C. Fischer: rescaling of NH var. moved to wrspeca
!        Modified 02-09-30 P. Smolikova : interface to WRSPECA for d4 in NH
!        O.Spaniel    : 03-04-15 cleaning-added interface wrspeca.h
!    R. El Khatib : 03-04-17 Cleanups
!     -------------------------------------------------------------------------
#endif

IMPLICIT NONE


CHARACTER(LEN=1):: CDCONF
CHARACTER(LEN=4):: CLINC
CHARACTER(LEN=8):: CLTYP(MAXFIELD)
CHARACTER(LEN=16):: CLLNOM
CHARACTER(LEN=16):: CLPARA(MAXFIELD)

CHARACTER(LEN=16), ALLOCATABLE :: CLNOMA(:)

INTEGER_M:: ILEV(MAXFIELD)

INTEGER_M, ALLOCATABLE :: ILNOMA(:)
INTEGER_M, ALLOCATABLE :: ILONGD(:)



REAL_B, ALLOCATABLE :: ZREALBUF(:,:)
REAL_B, ALLOCATABLE :: ZREALG(:,:)
REAL_B, ALLOCATABLE :: ZVALCO(:,:)
REAL_B, ALLOCATABLE :: ZZVALCO(:)


!     LOCAL INTEGER SCALARS
INTEGER_M:: IBF, IDIMG, IEF, IEND, IFCAN,&
             &IFIELD, IFIELDST, IFIELM, IFIELM1, IFISBA, &
             &IFL, JFLD, IREK, II, IINC, IINDEX, &
             &IJUMP, IMAXFL, IMAXFLSGP, &
             &INUMG, &
             &IOPROC, IREP, ISKIP, &
             &IST, IVALCO, &
             &J, JC, JCH, JDIM, JF, &
             &IJNUMG, JV

INTERFACE
#include "wrspeca.h"
END INTERFACE

!     ------------------------------------------------------------------
!*       1.   PREPARATIONS.
!             -------------

 INUMG=0
 IMAXFL=NGPP+NVSF+NVCLIP+NVCLIV+NVDIAG+NVO3ABC
 IMAXFLSGP=IMAXFL+2+NFLEVG*(2+NFPASS+NFTHER)+3
 IVALCO = MAX(NGPTOTG+2,NSEFRE+2)
 JDIM=2+NGPTOTG

 ALLOCATE (CLNOMA(IMAXFLSGP))
 ALLOCATE (ILNOMA(IMAXFLSGP))
 ALLOCATE (ILONGD(IMAXFLSGP))
 ALLOCATE (ZREALBUF(NGPTOT,IMAXFL))

 IF(LOUTPUT) WRITE(NULOUT,*) 'WRMLPPADM NSTEP=',NSTEP

 CALL SUARPIO(2)

 CALL INIFAOUT(IINC,CDCONF)

 ALLOCATE (ZREALG(NGPTOTG,IMAXFL))
 ALLOCATE (ZVALCO(IVALCO,IMAXFLSGP))
 ALLOCATE (ZZVALCO(IVALCO))

 CLNOMA=""
 ZREALG(:,:)=_ZERO_
 ZREALBUF(:,:)=_ZERO_
 ZVALCO=_ZERO_

!     ------------------------------------------------------------

!        1.2    COMPUTE T FROM RT AND Q
!               -----------------------

SELECT CASE (LSPRT)
  CASE (.TRUE.)
  SELECT CASE (LELAM)
    CASE (.TRUE.)
      CALL ESPECRT(1)
    CASE DEFAULT
      CALL SPECRTDM(1)
  END SELECT
END SELECT

!     ------------------------------------------------------------
!*       2.     SEND SPECTRAL DATA ON MODEL LEVELS.
!               -----------------------------------

IF (LRMLP.AND.(CDCONF == 'A').OR.(CDCONF == 'F').OR.(CDCONF == 'D').OR.&
 &(CDCONF == 'J')) THEN
  CALL WRSPECA(NTRJSH,SPVOR,SPDIV,SPT,SPQ,SPW,SPS,SPSV,SPSP,SPOR,&
   &SPSPD,SPSVD,SPVDAUX,SPO3,SPUB,SPVB,SP5SP) 
ENDIF


!     ------------------------------------------------------------
!*       3.    SEND OUT GRID POINT FIELDS.
!              ---------------------------

IF( (LRSUP.AND.(LMPHYS.OR.LEPHYS).AND.(CDCONF == 'A'.OR.&
 &CDCONF == 'F'.OR.CDCONF == 'P'.OR.CDCONF == 'X').OR.&
 &LOBSC1.OR.NCONF == 131).OR.&
 &(LELAM.AND.NCONF /= 601) ) THEN

!*       3.1    COPY FROM NPROMA FORMAT TO FIELD FORMAT

  IREK=IMAXFL
  IJUMP=MIN(NGPTOT,NPROMA)
  IFIELDST=IMAXFL
  IDIMG=NGPTOTG

  DO JCH=1,1

    IBF=(JCH-1)*IREK+1
    IEF=MIN(JCH*IREK,IFIELDST)
    ZREALBUF=_ZERO_

    IFIELM=0
    DO JF=IBF,IEF
      II=0
      IFIELM=IFIELM+1
      DO IST=1,NGPTOT,IJUMP
        IEND=MIN(IST+IJUMP-1,NGPTOT)
        ISKIP=IEND-IST+1
        DO J=IST,IEND
          IINDEX=II*IJUMP+(NFLDPTP(JF)-1)*ISKIP+J-IST+1
          ZREALBUF(J,IFIELM)=GPPBUF%GPBUF(IINDEX)
        ENDDO
        II=II+NGP
      ENDDO
    ENDDO

!*       3.2   SEND PROGNOSTIC FIELDS

    IFIELD=0
    IFIELM1=0

    DO JC=1,NCOC
      DO JV=1,NVOC
        IFIELD=IFIELD+1
        IF(IFIELD >= IBF.AND.IFIELD <= IEF) THEN
          IFIELM=IFIELD-IBF+1
          IF(COCEAN(JC,JV) /= '                ') THEN
            INUMG=INUMG+1
            CLTYP(INUMG)=COCEAN(JC,JV)(1:4)
            CLPARA(INUMG)=COCEAN(JC,JV)(5:)
            ILEV(INUMG)=0
            IJNUMG=INUMG
!  Send grid point field
            IF (NAGDIO(1,IJNUMG) /= MYPROC) THEN
              IOPROC=NAGDIO(1,IJNUMG)
              CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,ZREALBUF(1,IFIELM))
            ELSE
              DO J=1,NGPTOT
                ZREALG(J,INUMG)=ZREALBUF(J,IFIELM)
              ENDDO
            ENDIF
          ENDIF
        ENDIF
      ENDDO
    ENDDO

    DO JC=1,NCSS
      DO JV=1,NVSO
        IFIELD=IFIELD+1
        IF(IFIELD >= IBF.AND.IFIELD <= IEF) THEN
          IFIELM=IFIELD-IBF+1
          IF(CSOILB(JC,JV) /= '                ') THEN
            INUMG=INUMG+1
            CLTYP(INUMG)=CSOILB(JC,JV)(1:4)
            CLPARA(INUMG)=CSOILB(JC,JV)(5:)
            ILEV(INUMG)=0
            IJNUMG=INUMG
!  Send grid point field
            IF (NAGDIO(1,IJNUMG) /= MYPROC) THEN
              IOPROC=NAGDIO(1,IJNUMG)
              CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,ZREALBUF(1,IFIELM))
            ELSE
              DO J=1,NGPTOT
                ZREALG(J,INUMG)=ZREALBUF(J,IFIELM)
              ENDDO
            ENDIF
          ENDIF
        ENDIF
      ENDDO
    ENDDO

    DO JC=1,NCSV
      DO JV=1,NVEG
        IFIELD=IFIELD+1
        IF(IFIELD >= IBF.AND.IFIELD <= IEF) THEN
          IFIELM=IFIELD-IBF+1
          IF(CVEGET(JC,JV) /= '                ') THEN
            INUMG=INUMG+1
            CLTYP(INUMG)=CVEGET(JC,JV)(1:4)
            CLPARA(INUMG)=CVEGET(JC,JV)(5:)
            ILEV(INUMG)=0
            IJNUMG=INUMG
!  Send grid point field
            IF (NAGDIO(1,IJNUMG) /= MYPROC) THEN
              IOPROC=NAGDIO(1,IJNUMG)
              CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,ZREALBUF(1,IFIELM))
            ELSE
              DO J=1,NGPTOT
                ZREALG(J,INUMG)=ZREALBUF(J,IFIELM)
              ENDDO
            ENDIF
          ENDIF
        ENDIF
      ENDDO
    ENDDO

    DO JC=1,NCSN
      DO JV=1,NVSC
        IFIELD=IFIELD+1
        IF(IFIELD >= IBF.AND.IFIELD <= IEF) THEN
          IFIELM=IFIELD-IBF+1
          IF(CSNOWC(JC,JV) /= '                ') THEN
            INUMG=INUMG+1
            CLTYP(INUMG)=CSNOWC(JC,JV)(1:4)
            CLPARA(INUMG)=CSNOWC(JC,JV)(5:)
            ILEV(INUMG)=0
            IJNUMG=INUMG
!  Send grid point field
            IF (NAGDIO(1,IJNUMG) /= MYPROC) THEN
              IOPROC=NAGDIO(1,IJNUMG)
              CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,ZREALBUF(1,IFIELM))
            ELSE
              DO J=1,NGPTOT
                ZREALG(J,INUMG)=ZREALBUF(J,IFIELM)
              ENDDO
            ENDIF
          ENDIF
        ENDIF
      ENDDO
    ENDDO

    DO JV=1,NVSG
      IFIELD=IFIELD+1
      IF(IFIELD >= IBF.AND.IFIELD <= IEF) THEN
        IFIELM=IFIELD-IBF+1
        IF(CSNOWG(JV) /= '                ') THEN
          INUMG=INUMG+1
          CLTYP(INUMG)=CSNOWG(JV)(1:4)
          CLPARA(INUMG)=CSNOWG(JV)(5:)
          ILEV(INUMG)=0
          IJNUMG=INUMG
!  Send grid point field
          IF (NAGDIO(1,IJNUMG) /= MYPROC) THEN
            IOPROC=NAGDIO(1,IJNUMG)
            CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,ZREALBUF(1,IFIELM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,INUMG)=ZREALBUF(J,IFIELM)
            ENDDO
          ENDIF
        ENDIF
      ENDIF
    ENDDO

    DO JV=1,NVRS
      IFIELD=IFIELD+1
      IF(IFIELD >= IBF.AND.IFIELD <= IEF) THEN
        IFIELM=IFIELD-IBF+1
        IF(CRESVR(JV) /= '                ') THEN
          INUMG=INUMG+1
          CLTYP(INUMG)=CRESVR(JV)(1:4)
          CLPARA(INUMG)=CRESVR(JV)(5:)
          ILEV(INUMG)=0
          IJNUMG=INUMG
!  Send grid point field
          IF (NAGDIO(1,IJNUMG) /= MYPROC) THEN
            IOPROC=NAGDIO(1,IJNUMG)
            CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,ZREALBUF(1,IFIELM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,INUMG)=ZREALBUF(J,IFIELM)
            ENDDO
          ENDIF
        ENDIF
      ENDIF
    ENDDO

    DO JC=1,NCWV
      DO JV=1,NVWV
        IFIELD=IFIELD+1
        IF(IFIELD >= IBF.AND.IFIELD <= IEF) THEN
          IFIELM=IFIELD-IBF+1
          IF(CWAVES(JC,JV) /= '                ') THEN
            INUMG=INUMG+1
            CLTYP(INUMG)=CWAVES(JC,JV)(1:4)
            CLPARA(INUMG)=CWAVES(JC,JV)(5:)
            ILEV(INUMG)=0
            IJNUMG=INUMG
!  Send grid point field
            IF (NAGDIO(1,IJNUMG) /= MYPROC) THEN
              IOPROC=NAGDIO(1,IJNUMG)
              CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,ZREALBUF(1,IFIELM))
            ELSE
              DO J=1,NGPTOT
                ZREALG(J,INUMG)=ZREALBUF(J,IFIELM)
              ENDDO
            ENDIF
          ENDIF
        ENDIF
      ENDDO
    ENDDO

    DO JC=1,NCXP
      DO JV=1,NVXP
        IFIELD=IFIELD+1
        IF(IFIELD >= IBF.AND.IFIELD <= IEF) THEN
          IFIELM=IFIELD-IBF+1
          IF(CEXTRP(JC,JV) /= '                ') THEN
            INUMG=INUMG+1
            CLTYP(INUMG)=CEXTRP(JC,JV)(1:4)
            CLPARA(INUMG)=CEXTRP(JC,JV)(5:)
            ILEV(INUMG)=0
            IJNUMG=INUMG
!  Send grid point field
            IF (NAGDIO(1,IJNUMG) /= MYPROC) THEN
              IOPROC=NAGDIO(1,IJNUMG)
              CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,ZREALBUF(1,IFIELM))
            ELSE
              DO J=1,NGPTOT
                ZREALG(J,INUMG)=ZREALBUF(J,IFIELM)
              ENDDO
            ENDIF
          ENDIF
        ENDIF
      ENDDO
    ENDDO

    DO JV=1,NVXP2
      IFIELD=IFIELD+1
      IF(IFIELD >= IBF.AND.IFIELD <= IEF) THEN
        IFIELM=IFIELD-IBF+1
        IF(CXTRP2(JV) /= '                ') THEN
          INUMG=INUMG+1
          CLTYP(INUMG)=CXTRP2(JV)(1:4)
          CLPARA(INUMG)=CXTRP2(JV)(5:)
          ILEV(INUMG)=0
          IJNUMG=INUMG
!  Send grid point field
          IF (NAGDIO(1,IJNUMG) /= MYPROC) THEN
            IOPROC=NAGDIO(1,IJNUMG)
            CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,ZREALBUF(1,IFIELM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,INUMG)=ZREALBUF(J,IFIELM)
            ENDDO
          ENDIF
        ENDIF
      ENDIF
    ENDDO

    IF (LCANARI.AND.LSOLV) THEN
      IFISBA=5
    ELSE
      IFISBA=0
    ENDIF

    IFCAN=NVCAN-IFISBA
    DO JC=1,IFCAN
      IF(IFIELD >= IBF.AND.IFIELD <= IEF) THEN
        IF(CCANRI(JC) /= '                ') THEN
          IF(CCANRI(JC) /= 'SURFANALYSISMASK'.AND. &
           &CCANRI(JC) /= 'SURFSST.CLIM.   '     ) THEN
            INUMG=INUMG+1
            IFIELD=IFIELD+1
            IFIELM=IFIELD-IBF+1+IFIELM1
            CLTYP(INUMG)=CCANRI(JC)(1:4)
            CLPARA(INUMG)=CCANRI(JC)(5:)
            ILEV(INUMG)=0
            IJNUMG=INUMG
            IF (LRPLANE) THEN
              IF (CCANRI(JC) == 'CLSVENT.ZONAL   '.OR. &
               & CCANRI(JC) == 'CLSVENT.MERIDIEN'    ) &
               & ZREALBUF(:,IFIELM)=ZREALBUF(:,IFIELM)*GM(:)
            ENDIF
!  Send grid point field
            IF (NAGDIO(1,IJNUMG) /= MYPROC) THEN
              IOPROC=NAGDIO(1,IJNUMG)
              CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,ZREALBUF(1,IFIELM))
            ELSE
              DO J=1,NGPTOT
                ZREALG(J,INUMG)=ZREALBUF(J,IFIELM)
              ENDDO
            ENDIF
          ELSE
            IFIELM1=IFIELM1+1
          ENDIF
        ENDIF
      ENDIF
    ENDDO
    IFIELM1=IFIELM1+IFISBA

!*       3.3   SEND CLIMATOLOGICAL FIELDS

    DO JV=1,NVSF
      IFIELD=IFIELD+1
      IF(IFIELD >= IBF.AND.IFIELD <= IEF) THEN
        IFIELM=IFIELD-IBF+1+IFIELM1
        IF(CVARSF(JV) /= '                '.AND..NOT.LMCC01) THEN
          INUMG=INUMG+1
          CLTYP(INUMG)=CVARSF(JV)(1:4)
          CLPARA(INUMG)=CVARSF(JV)(5:)
          ILEV(INUMG)=0
          IJNUMG=INUMG
!  Send grid point field
          IF (NAGDIO(1,IJNUMG) /= MYPROC) THEN
            IOPROC=NAGDIO(1,IJNUMG)
            CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,ZREALBUF(1,IFIELM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,INUMG)=ZREALBUF(J,IFIELM)
            ENDDO
          ENDIF
        ENDIF
      ENDIF
    ENDDO

    DO JV=1,NVCLIP
      IFIELD=IFIELD+1
      IF(IFIELD >= IBF.AND.IFIELD <= IEF) THEN
        IFIELM=IFIELD-IBF+1+IFIELM1
        IF(CVCLIP(JV) /= '                '.AND..NOT.LMCC01) THEN
          INUMG=INUMG+1
          CLTYP(INUMG)=CVCLIP(JV)(1:4)
          CLPARA(INUMG)=CVCLIP(JV)(5:)
          ILEV(INUMG)=0
          IJNUMG=INUMG
!  Send grid point field
          IF (NAGDIO(1,IJNUMG) /= MYPROC) THEN
            IOPROC=NAGDIO(1,IJNUMG)
            CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,ZREALBUF(1,IFIELM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,INUMG)=ZREALBUF(J,IFIELM)
            ENDDO
          ENDIF
        ENDIF
      ENDIF
    ENDDO

    DO JV=1,NVCLIV
      IFIELD=IFIELD+1
      IF(IFIELD >= IBF.AND.IFIELD <= IEF) THEN
        IFIELM=IFIELD-IBF+1+IFIELM1
        IF(CVCLIV(JV) /= '                '.AND..NOT.LMCC01) THEN
          INUMG=INUMG+1
          CLTYP(INUMG)=CVCLIV(JV)(1:4)
          CLPARA(INUMG)=CVCLIV(JV)(5:)
          ILEV(INUMG)=0
          IJNUMG=INUMG
!  Send grid point field
          IF (NAGDIO(1,IJNUMG) /= MYPROC) THEN
            IOPROC=NAGDIO(1,IJNUMG)
            CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,ZREALBUF(1,IFIELM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,INUMG)=ZREALBUF(J,IFIELM)
            ENDDO
          ENDIF
        ENDIF
      ENDIF
    ENDDO

    DO JV=1,NVO3ABC
      IFIELD=IFIELD+1
      IF(IFIELD >= IBF.AND.IFIELD <= IEF) THEN
        IFIELM=IFIELD-IBF+1+IFIELM1
        IF(CVO3ABC(JV) /= '                '.AND..NOT.LMCC01) THEN
          INUMG=INUMG+1
          CLTYP(INUMG)=CVO3ABC(JV)(1:4)
          CLPARA(INUMG)=CVO3ABC(JV)(5:)
          ILEV(INUMG)=0
          IJNUMG=INUMG
!  Send grid point field
          IF (NAGDIO(1,IJNUMG) /= MYPROC) THEN
            IOPROC=NAGDIO(1,IJNUMG)
            CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,ZREALBUF(1,IFIELM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFIELD)=ZREALBUF(J,IFIELM)
            ENDDO
          ENDIF
        ENDIF
      ENDIF
    ENDDO

    DO JV=1,NVDIAG
      IFIELD=IFIELD+1
      IF(IFIELD >= IBF.AND.IFIELD <= IEF) THEN
        IFIELM=IFIELD-IBF+1+IFIELM1
        IF(CVDIAG(JV) /= '                ') THEN
          INUMG=INUMG+1
          CLTYP(INUMG)=CVDIAG(JV)(1:4)
          CLPARA(INUMG)=CVDIAG(JV)(5:)
          ILEV(INUMG)=0
          IJNUMG=INUMG
!  Send grid point field
          IF (NAGDIO(1,IJNUMG) /= MYPROC) THEN
            IOPROC=NAGDIO(1,IJNUMG)
            CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,ZREALBUF(1,IFIELM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,INUMG)=ZREALBUF(J,IFIELM)
            ENDDO
          ENDIF
        ENDIF
      ENDIF
    ENDDO

  ENDDO

ELSE

  IJNUMG=0
  WRITE(UNIT=NULOUT,FMT='(A)')'!!!! SURFACE FIELDS NOT WRITTEN'

ENDIF   ! IF(LRSUP.AND.(LMPHYS.OR.LEPHYS) ...


NBGOUT=IJNUMG   ! used in diwrgrid and wrdisfa

DO JFLD=1,NBGOUT
  IF (NAGDIO(1,JFLD) == MYPROC) THEN
!  Recv grid point field and write it
    IOPROC=NAGDIO(1,JFLD)
    CALL DIWRGRID(IOPROC,JFLD,1,IDIMG,ZREALG(1,JFLD))
    CALL FACOND (IREP,NTRJSH,CLTYP(JFLD),1,CLPARA(JFLD),&
     &ZREALG(1,JFLD),.FALSE.,CLNOMA(JFLD),ILNOMA(JFLD),&
     &ZVALCO(1,JFLD),ILONGD(JFLD))
    IF (MYPROC /= 1)&
     &CALL DICOMOUT(CLNOMA(JFLD),ILNOMA(JFLD),ZVALCO(1,JFLD),&
     &ILONGD(JFLD),JDIM,JFLD+3000,NBGOUT)
    IF(LOUTPUT)&
     &WRITE(NULOUT,'(2X,A,A,I3.3,'' WRITTEN TO ARPEGE FILE '')')&
     &CLTYP(JFLD),CLPARA(JFLD),ILEV(JFLD)
  ENDIF
ENDDO

IF (MYPROC == 1) THEN
  DO IFL=1,NBGOUT
    IF (NAGDIO(1,IFL) /= 1)&
     &CALL DICOMOUT(CLNOMA(IFL),ILNOMA(IFL),ZVALCO(1,IFL),&
     &ILONGD(IFL),JDIM,IFL+3000,NBGOUT)
    CLLNOM=CLNOMA(IFL)
    ZZVALCO=_ZERO_
    ZZVALCO(1:ILONGD(IFL))=ZVALCO(1:ILONGD(IFL),IFL)
    CALL FAISAN (IREP,NTRJSH,CLLNOM(1:ILNOMA(IFL)),ZZVALCO,ILONGD(IFL))
  ENDDO
ENDIF

DEALLOCATE (ZVALCO)
DEALLOCATE (ZZVALCO)
DEALLOCATE (ILNOMA)
DEALLOCATE (ILONGD)
DEALLOCATE (CLNOMA)

IF (ALLOCATED(ZREALBUF)) DEALLOCATE(ZREALBUF)
IF (ALLOCATED(ZREALG)) DEALLOCATE(ZREALG)

!      -----------------------------------------------------------
!*       4.    WRITE OUT UPPER AIR GRID POINT FIELDS.
!              --------------------------------------

 IF (LGPUA) THEN
   CALL WRGRIDUA(NTRJSH)
 ENDIF

 
!     ------------------------------------------------------------------
!*       5.    WRITE INSTANTANEOUS DIAGNOSTICS.
!              --------------------------------

IF (LXFU.AND.LFBDAP.AND.&
    &(CDCONF == 'A'.OR.CDCONF == 'F'.OR.CDCONF == 'X')) THEN
  CALL WRXFUDM(NTRJSH)
ENDIF


!     ------------------------------------------------------------------
!*       6.    WRITE CUMULATED DIAGNOSTICS.
!              ----------------------------

IF (LCUMFU.AND.LFBDAP.AND.&
    &(((CDCONF == 'A'.OR.CDCONF == 'F').AND.(NSTEP > 0)).OR.&
    &(CDCONF == 'G'))) THEN
  CALL WRFUDM(NTRJSH)
ENDIF


!     ------------------------------------------------------------------
!*       7.    CLOSE FILES.
!              ------------

IF (MYPROC <= NSTROUT) THEN
  IF (MYPROC == 1) THEN
    IF (LRFILAF) THEN
      CALL LFILAF(IREP,NTRJSH,.FALSE.)
    ENDIF
    CALL FAIRME(IREP,NTRJSH,'KEEP')
    IF ((NSTEP >= 0).AND.(CDCONF == 'A'.OR.CDCONF == 'F'.OR.&
     &CDCONF == 'P'.OR.CDCONF == 'X')) THEN
      OPEN (UNIT=NULHWF,FILE=CFNHWF,FORM='FORMATTED')
      REWIND(NULHWF)
      WRITE(CLINC,'(I4.4)') IINC
      WRITE(NULHWF,'(A4)') CLINC
      CLOSE(UNIT=NULHWF,STATUS='KEEP')
    ENDIF
  ELSE
    CALL FAIRME(IREP,NTRJSH,'DELETE')
  ENDIF
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE WRMLPPADM
