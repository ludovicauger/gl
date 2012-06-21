SUBROUTINE WRMLPPADM(CDCONF)


#include "tsmbkind.h"

USE YEMCT0   , ONLY : NGRSP
USE YEMSP    , ONLY : SPUB     ,SPVB
USE YOEPHY   , ONLY : LEPHYS
USE YOMCFU   , ONLY : LCUMFU
USE YOMCT0   , ONLY : LCANARI  ,LELAM    ,LFBDAP   ,LNHDYN   ,&
                    & LOBSC1   ,LOUTPUT  ,LRPLANE  ,LSPRT    ,NCONF    ,&
                    & NPRTRW
USE YOMCT1   , ONLY : LRFILAF
USE YOMCT3   , ONLY : NSTEP
USE YOMDIM   , ONLY : LGPUA    ,LSPI     ,LSPL     ,LSPO3    ,LSPQ     ,&
                    & NDGENL   ,NDGLG    ,NDGSAL   ,NDLON    ,NFGPUA   ,&
                    & NFLEVG   ,NFLEVL   ,NFLSUR   ,NFPASS   ,NFTHER   ,&
                    & NGPBLKS  ,NPROMA   ,NSEFRE   ,NSPEC2   ,NSPEC2G
USE YOMDPHY  , ONLY : NCOC     ,NCSN     ,NCSS     ,NCSV     ,NCWV     ,&
                    & NCXP     ,NGP      ,NGPP     ,NVCAN    ,NVCLIP   ,&
                    & NVCLIV   ,NVDIAG   ,NVEG     ,NVOC     ,NVRS     ,&
                    & NVSC     ,NVSF     ,NVSG     ,NVSO     ,NVWV     ,&
                    & NVXP     ,NVXP2
USE YOMDYN   , ONLY : NLOSP    ,SIDELP   ,SIDPHI   ,SITLAF
USE YOMGC    , ONLY : GM
USE YOMGEM   , ONLY : NBDYSZ   ,NGPTOT   ,NGPTOTG  ,NSTAGP
USE YOMGPPB  , ONLY : GPPBUF
USE YOMIOS   , ONLY : NEXPBGP
USE YOMLAP   , ONLY : NVALUE   ,RLAPDI   ,RLAPIN
USE YOMLUN   , ONLY : NTRJSH   ,NULHWF   ,NULOUT
USE YOMMCC   , ONLY : LMCC01
USE YOMMP    , ONLY : MYLEVS   ,MYPROC   ,MYSETV   ,MYSETW   ,NBSETSP  ,&
                    & NONL     ,NPTRFLOFF,NPTRLL   ,NSTA     ,NSTROUT  ,&
                    & NBSETLEV
USE YOMAFN   , ONLY : TFP_SCVA
USE YOMMPG   , ONLY : NPOSSP
USE YOMOP    , ONLY : CFNHWF   ,MAXFIELD ,NAGDIO   ,NASPIO   ,NBGOUT   ,&
                    & NBSOUT
USE YOMPHY   , ONLY : LMPHYS   ,LSOLV
USE YOMPHYDS , ONLY : CCANRI   ,CEXTRP   ,COCEAN   ,CRESVR   ,CSNOWC   ,&
                    & CSNOWG   ,CSOILB   ,CVARSF   ,CVCLIP   ,CVCLIV   ,&
                    & CVDIAG   ,CVEGET   ,CWAVES   ,CXTRP2   ,NFLDPTP
USE YOMPPC   , ONLY : LRMLP    ,LRSUP
USE YOMSENS  , ONLY : LGRVOL
USE YOMSP    , ONLY : SP5SP    ,SPDIV    ,SPHV     ,SPOR     ,SPSP     ,&
                    & SPSPD    ,SPSV     ,SPSVD    ,SPVOR
USE YOMVAR   , ONLY : LTWGRA
USE YOMVV1   , ONLY : VVP00
USE YOMXFU   , ONLY : LXFU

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
!     -------------------------------------------------------------------------
#endif

IMPLICIT NONE


CHARACTER(LEN=1) :: CDCONF
CHARACTER(LEN=4) :: CLINC
CHARACTER(LEN=8) :: CLTYP(MAXFIELD)
CHARACTER(LEN=16) :: CLHER(NFTHER)
CHARACTER(LEN=16) :: CLLNOM
CHARACTER(LEN=16) :: CLPARA(MAXFIELD)

CHARACTER(LEN=16), ALLOCATABLE :: CLNOMA(:)

INTEGER_M :: ILEV(MAXFIELD)

INTEGER_M, ALLOCATABLE :: ILNOMA(:)
INTEGER_M, ALLOCATABLE :: ILONGD(:)


REAL_B :: ZDATA(NSEFRE)
REAL_B :: ZGDSP(NBDYSZ),ZGDSP5(NBDYSZ)
REAL_B :: ZSPECBUF(NSPEC2)
REAL_B :: ZSPECG(NSPEC2G,2+NFLEVG*(2+NFPASS+NFTHER))
REAL_B :: ZSPU(NFLSUR,NSPEC2),ZSPV(NFLSUR,NSPEC2)

REAL_B, ALLOCATABLE :: ZREALBUF(:,:)
REAL_B, ALLOCATABLE :: ZREALG(:,:)
REAL_B, ALLOCATABLE :: ZVALCO(:,:)
REAL_B, ALLOCATABLE :: ZZVALCO(:)


!     LOCAL INTEGER SCALARS
INTEGER_M :: IBF, IDIMG, IDMOPL, IEF, IEND, IFCAN,&
             &IFIELD, IFIELDST, IFIELM, IFIELM1, IFISBA, &
             &IFL, IFLD, IFLDSCH, IFTHER, II, IINC, IINDEX, &
             &IJUMP, IMAXFL, IMAXFLSGP, INBCSP, INBPDG, &
             &IND, INGRIB, INGRIG, INUMG, INUML, &
             &IOPROC, IPUILA, IREP, IROF, ISKIP, &
             &ISPD, IST, ISTRON, ISVD, IVALCO, &
             &J, JC, JCH, JDIM, JF, JFLD, JGL, JJ, JLEV, &
             &JLEVG, JLON, JNM, JNUMG, JSE, JSP, JV, JVAR, &
             &IBSETV


!     LOCAL REAL SCALARS
REAL_B :: ZWGHT

!     ------------------------------------------------------------------
!*       1.   PREPARATIONS.
!             -------------

 INUMG=0
 INUML=0
 IMAXFL=NGPP+NVSF+NVCLIP+NVCLIV+NVDIAG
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
 ZDATA(:)=_ZERO_
 ZREALG(:,:)=_ZERO_
 ZREALBUF(:,:)=_ZERO_
 ZVALCO=_ZERO_


!     ------------------------------------------------------------
!*       2.     SEND SPECTRAL DATA ON MODEL LEVELS.
!               -----------------------------------

IF(LRMLP.AND.&
 &(CDCONF == 'A').OR.(CDCONF == 'F').OR.&
 &(CDCONF == 'D').OR.(CDCONF == 'J')) THEN

  IF(LELAM) THEN

!*    2.1   ALADIN PASSAGE AU VENT PHYSIQUE

    CALL EVDUVGEO(NFLSUR,NFLEVL,SPVOR,SPDIV,SPUB,SPVB,ZSPU,ZSPV)

    IF(LOUTPUT) WRITE(NULOUT,*) 'ALA WRMLPPADM : COMPOSANTE U DU VENT'
    INUML=INUMG+NPTRLL(MYSETV)-1
    DO JLEV=1,NFLEVL
      JLEVG=NPTRLL(MYSETV)+JLEV-1
      INUML=INUML+1
      DO JSE=1,NSPEC2
        ZSPECBUF(JSE) = ZSPU(JLEV,JSE)
      ENDDO
!  Send spectral fields
      IF (NASPIO(1,INUML) /= MYPROC) THEN
        IOPROC=NASPIO(1,INUML)
        CALL DIWRSPE0(IOPROC,NBSETLEV(JLEVG),1,0,NSPEC2,1,NPOSSP,NPRTRW,&
         &ZSPECBUF)
      ELSE
        IND=1
        DO JSP=NPOSSP(MYSETW),NPOSSP(MYSETW+1)-1
          ZSPECG(JSP,INUML)=ZSPECBUF(IND)
          IND=IND+1
        ENDDO
      ENDIF
    ENDDO
    DO JLEV=1,NFLEVG
      INUMG=INUMG+1
      CLTYP(INUMG)='S       '
      CLPARA(INUMG)='WIND.U.PHYS     '
      ILEV(INUMG)=JLEV
    ENDDO

    IF(LOUTPUT) WRITE(NULOUT,*) 'ALA WRMLPPADM : COMPOSANTE V DU VENT'
    INUML=INUMG+NPTRLL(MYSETV)-1
    DO JLEV=1,NFLEVL
      JLEVG=NPTRLL(MYSETV)+JLEV-1
      INUML=INUML+1
      DO JSE=1,NSPEC2
        ZSPECBUF(JSE) = ZSPV(JLEV,JSE)
      ENDDO
!  Send spectral fields
      IF (NASPIO(1,INUML) /= MYPROC) THEN
        IOPROC=NASPIO(1,INUML)
        CALL DIWRSPE0(IOPROC,NBSETLEV(JLEVG),1,0,NSPEC2,1,NPOSSP,NPRTRW,&
         &ZSPECBUF)
      ELSE
        IND=1
        DO JSP=NPOSSP(MYSETW),NPOSSP(MYSETW+1)-1
          ZSPECG(JSP,INUML)=ZSPECBUF(IND)
          IND=IND+1
        ENDDO
      ENDIF
    ENDDO

    DO JLEV=1,NFLEVG
      INUMG=INUMG+1
      CLTYP(INUMG)='S       '
      CLPARA(INUMG)='WIND.V.PHYS     '
      ILEV(INUMG)=JLEV
    ENDDO

! END  ALADIN WIND u & v

  ELSE

!*       2.2   ARPEGE CODE AND SEND OUT VORTICITY.

    IF(LOUTPUT) WRITE(NULOUT,*) 'WRMLPPADM : VORTICITY'
    INUML=INUMG+NPTRLL(MYSETV)-1
    DO JLEV=1,NFLEVL
      JLEVG=NPTRLL(MYSETV)+JLEV-1
      INUML=INUML+1
      IF(.NOT.LTWGRA)THEN
        DO JNM=1,NSPEC2
          ZSPECBUF(JNM)=SPVOR(JLEV,JNM)*RLAPIN(NVALUE(JNM))
        ENDDO
      ELSE
!          Write gradient w.r.t input variables
        ZWGHT=_ONE_
        IF(LGRVOL) ZWGHT=_ONE_/SIDELP(MYLEVS(JLEV))
        DO JNM=1,NSPEC2
          ZSPECBUF(JNM)=SPVOR(JLEV,JNM)*RLAPDI(NVALUE(JNM))*ZWGHT
        ENDDO
      ENDIF
!  Send spectral fields
      IF (NASPIO(1,INUML) /= MYPROC) THEN
        IOPROC=NASPIO(1,INUML)
        CALL DIWRSPE0(IOPROC,NBSETLEV(JLEVG),1,0,NSPEC2,1,NPOSSP,NPRTRW,&
         &ZSPECBUF)
      ELSE
        IND=1
        DO JSP=NPOSSP(MYSETW),NPOSSP(MYSETW+1)-1
          ZSPECG(JSP,INUML)=ZSPECBUF(IND)
          IND=IND+1
        ENDDO
      ENDIF
    ENDDO

    DO JLEV=1,NFLEVG
      INUMG=INUMG+1
      CLTYP(INUMG)='S       '
      CLPARA(INUMG)='FONC.COURANT    '
      ILEV(INUMG)=JLEV
    ENDDO

!*       2.3  ARPEGE CODE AND SEND OUT DIVERGENCE.

    IF(LOUTPUT) WRITE(NULOUT,*) 'WRMLPPADM : DIVERGENCE'
    INUML=INUMG+NPTRLL(MYSETV)-1
    DO JLEV=1,NFLEVL
      JLEVG=NPTRLL(MYSETV)+JLEV-1
      INUML=INUML+1
      IF(.NOT.LTWGRA)THEN
        DO JNM=1,NSPEC2
          ZSPECBUF(JNM)=SPDIV(JLEV,JNM)*RLAPIN(NVALUE(JNM))
        ENDDO
      ELSE
!          Write gradient w.r.t input variables
        ZWGHT=_ONE_
        IF(LGRVOL) ZWGHT=_ONE_/SIDELP(MYLEVS(JLEV))
        DO JNM=1,NSPEC2
          ZSPECBUF(JNM)=SPDIV(JLEV,JNM)*RLAPDI(NVALUE(JNM))*ZWGHT
        ENDDO
      ENDIF
!  Send spectral fields
      IF (NASPIO(1,INUML) /= MYPROC) THEN
        IOPROC=NASPIO(1,INUML)
        CALL DIWRSPE0(IOPROC,NBSETLEV(JLEVG),1,0,NSPEC2,1,NPOSSP,NPRTRW,&
         &ZSPECBUF)
      ELSE
        IND=1
        DO JSP=NPOSSP(MYSETW),NPOSSP(MYSETW+1)-1
          ZSPECG(JSP,INUML)=ZSPECBUF(IND)
          IND=IND+1
        ENDDO
      ENDIF
    ENDDO

    DO JLEV=1,NFLEVG
      INUMG=INUMG+1
      CLTYP(INUMG)='S       '
      CLPARA(INUMG)='POT.VITESSE     '
      ILEV(INUMG)=JLEV
    ENDDO

ENDIF !  IF(LELAM) ARPEGE VORTICITY, DIVERGENCE, POT.VITESSE

!*    2.4   CODE AND SEND OUT THERMODYNAMIC VARIABLES.

  IF(.NOT.LELAM) THEN
    IF(LNHDYN) THEN
      DO JLEV=1,NFLEVL
        IF(.NOT.LTWGRA)THEN
          DO JJ=1,NSPEC2
            SPSPD(JLEV,JJ)=SPSPD(JLEV,JJ)*SITLAF(JLEV)
            SPSVD(JLEV,JJ)=SPSVD(JLEV,JJ)*SIDPHI(JLEV)
          ENDDO
        ELSE
!             Write radient w.r.t input variables
          ZWGHT=_ONE_
          IF(LGRVOL) ZWGHT=_ONE_/SIDELP(MYLEVS(JLEV))
          DO JJ=1,NSPEC2
            SPSPD(JLEV,JJ)=SPSPD(JLEV,JJ)/SITLAF(JLEV)*ZWGHT
            SPSVD(JLEV,JJ)=SPSVD(JLEV,JJ)/SIDPHI(JLEV)*ZWGHT
          ENDDO
        ENDIF
      ENDDO
    ENDIF ! (LNHDYN)
  ENDIF ! (.NOT.LELAM)

  IFTHER=0
  IF (NFTHER >= 1) THEN
    IF ((.NOT.LELAM).OR.(LELAM.AND.(.NOT.LSPRT))) THEN
      IFTHER=IFTHER+1
      CLHER(IFTHER)='TEMPERATURE     '
    ENDIF ! ((.NOT.LELAM).OR.(LELAM.AND.(.NOT.LSPRT)))
    IF (LSPQ) THEN
      IFTHER=IFTHER+1
      CLHER(IFTHER)='HUMI.SPECIFIQUE '
    ENDIF
    IF (LSPO3) THEN
      IFTHER=IFTHER+1
      CLHER(IFTHER)='OZONE           '
    ENDIF
    IF (LSPL) THEN
      IFTHER=IFTHER+1
      CLHER(IFTHER)='EAU.LIQUIDE     '
    ENDIF
    IF (LSPI) THEN
      IFTHER=IFTHER+1
      CLHER(IFTHER)='EAU.SOLIDE      '
    ENDIF
    IF (LNHDYN) THEN
      IFTHER=IFTHER+1
      CLHER(IFTHER)='PRESS.DEPARTURE '
      ISPD=IFTHER
      IFTHER=IFTHER+1
      CLHER(IFTHER)='VERTIC.DIVERGENC'
      ISVD=IFTHER
    ENDIF ! (LNHDYN)
    IF (IFTHER < NFTHER) THEN
      DO JVAR=IFTHER+1,NFTHER
        WRITE(UNIT=CLHER(JVAR),FMT='(''THERMODY'',I4.4)') JVAR
      ENDDO
    ENDIF
  ENDIF ! IF (NFTHER >= 1)

  DO JVAR=1,NFTHER

    IF(LOUTPUT) WRITE(NULOUT,*) 'WRMLPPADM : THERMODYNAMIC VARIABLE ',JVAR
    INUML=INUMG+NPTRLL(MYSETV)-1
    DO JLEV=1,NFLEVL
      JLEVG=NPTRLL(MYSETV)+JLEV-1
      INUML=INUML+1

      IF(LNHDYN) THEN
        IF(JVAR == ISPD) THEN
          DO JJ=1,NSPEC2
            ZSPECBUF(JJ)=SPHV(JLEV,JJ,JVAR)*SITLAF(JLEV)
          ENDDO
        ELSEIF(JVAR == ISVD) THEN
          DO JJ=1,NSPEC2
            ZSPECBUF(JJ)=SPHV(JLEV,JJ,JVAR)*SIDPHI(JLEV)
          ENDDO
        ELSE
          DO JJ=1,NSPEC2
            ZSPECBUF(JJ)=SPHV(JLEV,JJ,JVAR)
          ENDDO
        ENDIF

      ELSE

        ZWGHT=_ONE_
        IF(LTWGRA.AND.LGRVOL) ZWGHT=_ONE_/SIDELP(MYLEVS(JLEV))
        DO JJ=1,NSPEC2
          ZSPECBUF(JJ)=SPHV(JLEV,JJ,JVAR)*ZWGHT
        ENDDO

      ENDIF ! (LNHDYN)

!  Send spectral fields
      IF (NASPIO(1,INUML) /= MYPROC) THEN
        IOPROC=NASPIO(1,INUML)
        CALL DIWRSPE0(IOPROC,NBSETLEV(JLEVG),1,0,NSPEC2,1,NPOSSP,NPRTRW,&
         &ZSPECBUF)
      ELSE
        IND=1
        DO JSP=NPOSSP(MYSETW),NPOSSP(MYSETW+1)-1
          ZSPECG(JSP,INUML)=ZSPECBUF(IND)
          IND=IND+1
        ENDDO
      ENDIF
    ENDDO

    DO JLEV=1,NFLEVG
      INUMG=INUMG+1
      CLTYP(INUMG)='S       '
      CLPARA(INUMG)=CLHER(JVAR)
      ILEV(INUMG)=JLEV
    ENDDO

  ENDDO  ! JVAR

!*       2.5  CODE AND SEND OUT SURFACE PRESSURE.

  IF(LOUTPUT) WRITE(NULOUT,*) 'WRMLPPADM : SURFACE PRESSURE'

  IF (MYSETV == NBSETSP) THEN

    ZSPECBUF(1:NSPEC2)=SPSP(1:NSPEC2)

    IF (LTWGRA.AND.(NLOSP /= 1).AND.(.NOT.LELAM)) THEN
!           Write gradient w.r.t. surface pressure
!           dJ/dps=dJ/(ps.dLogps)
      WRITE(NULOUT,*) ' CONVERTING GRAD/LOGSP INTO GRAD/SP'
      CALL SPEREE(1,1,ZSPECBUF,ZGDSP)
      IF(NCONF/100 /= 1)THEN
        ZSPECBUF(1:NSPEC2)=SP5SP(1:NSPEC2)
        CALL SPEREE(1,1,ZSPECBUF,ZGDSP5)
      ELSE
!             In variational, SP5SP is corrupted by COSJC and COSJG
!             Use approximate Ps=1015hPa
        DO JGL=NDGSAL,NDGENL
          IROF=NSTAGP(JGL)
          DO JLON=NSTA(NPTRFLOFF+JGL,MYSETV),NSTA(NPTRFLOFF+JGL,&
           &MYSETV)+NONL(NPTRFLOFF+JGL,MYSETV)-1
            IROF=IROF+1
            ZGDSP5(IROF)=LOG(VVP00)
          ENDDO
        ENDDO
      ENDIF ! (NCONF/100 /= 1)

      DO JGL=NDGSAL,NDGENL
        IROF=NSTAGP(JGL)
        DO JLON=NSTA(NPTRFLOFF+JGL,MYSETV),NSTA(NPTRFLOFF+JGL,&
         &MYSETV)+NONL(NPTRFLOFF+JGL,MYSETV)-1
          IROF=IROF+1
          ZGDSP(IROF)=ZGDSP(IROF)/EXP(ZGDSP5(IROF))
        ENDDO
      ENDDO
      CALL REESPE(1,1,ZSPECBUF,ZGDSP)
    ENDIF ! (LTWGRA.AND.(NLOSP /= 1).AND.(.NOT.LELAM))

!  Send spectral fields
    INUML=INUML+1
    IF (NASPIO(1,INUML) /= MYPROC) THEN
      IOPROC=NASPIO(1,INUML)
      CALL DIWRSPE0(IOPROC,NBSETSP,1,0,NSPEC2,1,NPOSSP,NPRTRW,ZSPECBUF)
    ELSE
      IND=1
      DO JSP=NPOSSP(MYSETW),NPOSSP(MYSETW+1)-1
        ZSPECG(JSP,INUML)=ZSPECBUF(IND)
        IND=IND+1
      ENDDO
    ENDIF ! (NASPIO(1,INUML) /= MYPROC)

  ENDIF ! (MYSETV == NBSETSP)

  INUMG=INUMG+1
  CLTYP(INUMG)='SURF    '
  CLPARA(INUMG)='PRESSION        '
  ILEV(INUMG)=0

!*       2.6  CODE AND SEND OUT OROGRAPHY.

  IF(LOUTPUT) WRITE(NULOUT,*) 'WRMLPPADM : OROGRAPHY'
  INUML=INUMG+1
!  Send spectral fields
  IF (NASPIO(1,INUML) /= MYPROC) THEN
    IOPROC=NASPIO(1,INUML)
    ZSPECBUF(1:NSPEC2)=SPOR(1:NSPEC2)
    CALL DIWRSPE0(IOPROC,NBSETSP,1,0,NSPEC2,1,NPOSSP,NPRTRW,ZSPECBUF)
  ELSE
    IND=1
    DO JSP=NPOSSP(MYSETW),NPOSSP(MYSETW+1)-1
      ZSPECG(JSP,INUML)=SPOR(IND)
      IND=IND+1
    ENDDO
  ENDIF

  INUMG=INUMG+1
  CLTYP(INUMG)='SPECSURF'
  CLPARA(INUMG)='GEOPOTENTIEL'
  ILEV(INUMG)=0

!*       2.7  CODE AND SEND OUT SCALAR VARIABLES.

  DO JVAR=1,NFPASS

    IF(LOUTPUT) WRITE(NULOUT,*) 'WRMLPPADM : SCALAR  ',JVAR
    INUML=INUMG+NPTRLL(MYSETV)-1
    DO JLEV=1,NFLEVL
      JLEVG=NPTRLL(MYSETV)+JLEV-1
      INUML=INUML+1
      ZWGHT=_ONE_
      IF(LTWGRA.AND.LGRVOL) ZWGHT=_ONE_/SIDELP(MYLEVS(JLEV))
      DO JSP=1,NSPEC2
        ZSPECBUF(JSP)=SPSV(JLEV,JSP,JVAR)
      ENDDO
!  Send spectral fields
      IF (NASPIO(1,INUML) /= MYPROC) THEN
        IOPROC=NASPIO(1,INUML)
        CALL DIWRSPE0(IOPROC,NBSETLEV(JLEVG),1,0,NSPEC2,1,NPOSSP,NPRTRW,&
         &ZSPECBUF)
      ELSE
        IND=1
        DO JSP=NPOSSP(MYSETW),NPOSSP(MYSETW+1)-1
          ZSPECG(JSP,INUML)=ZSPECBUF(IND)
          IND=IND+1
        ENDDO
      ENDIF
    ENDDO

    DO JLEV=1,NFLEVG
      INUMG=INUMG+1
      CLTYP(INUMG)='S       '
      CLPARA(INUMG)=TFP_SCVA(JVAR)%CLNAME(1:12)
      ILEV(INUMG)=JLEV
    ENDDO

  ENDDO   ! JVAR

  NBSOUT=INUMG   ! used in diwrgrid and wrdisfa

ENDIF   !  (LRMLP.AND. .....


!     ------------------------------------------------------------
!*       3.    SEND OUT GRID POINT FIELDS.
!              ---------------------------

IF( (LRSUP.AND.(LMPHYS.OR.LEPHYS).AND.(CDCONF == 'A'.OR.&
 &CDCONF == 'F'.OR.CDCONF == 'P'.OR.CDCONF == 'X').OR.&
 &LOBSC1.OR.NCONF == 151.OR.NCONF == 131.OR.NCONF == 101).OR.&
 &(LELAM.AND.NCONF /= 601) ) THEN

!*       3.1    COPY FROM NPROMA FORMAT TO FIELD FORMAT

  IFLDSCH=IMAXFL
  IJUMP=MIN(NGPTOT,NPROMA)
  IFIELDST=IMAXFL
  IDIMG=NGPTOTG

  DO JCH=1,1

    IBF=(JCH-1)*IFLDSCH+1
    IEF=MIN(JCH*IFLDSCH,IFIELDST)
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
            JNUMG=INUMG-NBSOUT
!  Send grid point field
            IF (NAGDIO(1,JNUMG) /= MYPROC) THEN
              IOPROC=NAGDIO(1,JNUMG)
              CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,ZREALBUF(1,IFIELM))
            ELSE
              DO J=1,NGPTOT
                ZREALG(J,IFIELD)=ZREALBUF(J,IFIELM)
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
            JNUMG=INUMG-NBSOUT
!  Send grid point field
            IF (NAGDIO(1,JNUMG) /= MYPROC) THEN
              IOPROC=NAGDIO(1,JNUMG)
              CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,ZREALBUF(1,IFIELM))
            ELSE
              DO J=1,NGPTOT
                ZREALG(J,IFIELD)=ZREALBUF(J,IFIELM)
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
            JNUMG=INUMG-NBSOUT
!  Send grid point field
            IF (NAGDIO(1,JNUMG) /= MYPROC) THEN
              IOPROC=NAGDIO(1,JNUMG)
              CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,ZREALBUF(1,IFIELM))
            ELSE
              DO J=1,NGPTOT
                ZREALG(J,IFIELD)=ZREALBUF(J,IFIELM)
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
            JNUMG=INUMG-NBSOUT
!  Send grid point field
            IF (NAGDIO(1,JNUMG) /= MYPROC) THEN
              IOPROC=NAGDIO(1,JNUMG)
              CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,ZREALBUF(1,IFIELM))
            ELSE
              DO J=1,NGPTOT
                ZREALG(J,IFIELD)=ZREALBUF(J,IFIELM)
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
          JNUMG=INUMG-NBSOUT
!  Send grid point field
          IF (NAGDIO(1,JNUMG) /= MYPROC) THEN
            IOPROC=NAGDIO(1,JNUMG)
            CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,ZREALBUF(1,IFIELM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFIELD)=ZREALBUF(J,IFIELM)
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
          JNUMG=INUMG-NBSOUT
!  Send grid point field
          IF (NAGDIO(1,JNUMG) /= MYPROC) THEN
            IOPROC=NAGDIO(1,JNUMG)
            CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,ZREALBUF(1,IFIELM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFIELD)=ZREALBUF(J,IFIELM)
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
            JNUMG=INUMG-NBSOUT
!  Send grid point field
            IF (NAGDIO(1,JNUMG) /= MYPROC) THEN
              IOPROC=NAGDIO(1,JNUMG)
              CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,ZREALBUF(1,IFIELM))
            ELSE
              DO J=1,NGPTOT
                ZREALG(J,IFIELD)=ZREALBUF(J,IFIELM)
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
            JNUMG=INUMG-NBSOUT
!  Send grid point field
            IF (NAGDIO(1,JNUMG) /= MYPROC) THEN
              IOPROC=NAGDIO(1,JNUMG)
              CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,ZREALBUF(1,IFIELM))
            ELSE
              DO J=1,NGPTOT
                ZREALG(J,IFIELD)=ZREALBUF(J,IFIELM)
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
          JNUMG=INUMG-NBSOUT
!  Send grid point field
          IF (NAGDIO(1,JNUMG) /= MYPROC) THEN
            IOPROC=NAGDIO(1,JNUMG)
            CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,ZREALBUF(1,IFIELM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFIELD)=ZREALBUF(J,IFIELM)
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
            JNUMG=INUMG-NBSOUT
            IF (LRPLANE) THEN
              IF (CCANRI(JC) == 'CLSVENT.ZONAL   '.OR. &
               & CCANRI(JC) == 'CLSVENT.MERIDIEN'    ) &
               & ZREALBUF(:,IFIELM)=ZREALBUF(:,IFIELM)*GM(:)
            ENDIF
!  Send grid point field
            IF (NAGDIO(1,JNUMG) /= MYPROC) THEN
              IOPROC=NAGDIO(1,JNUMG)
              CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,ZREALBUF(1,IFIELM))
            ELSE
              DO J=1,NGPTOT
                ZREALG(J,IFIELD)=ZREALBUF(J,IFIELM)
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
          JNUMG=INUMG-NBSOUT
!  Send grid point field
          IF (NAGDIO(1,JNUMG) /= MYPROC) THEN
            IOPROC=NAGDIO(1,JNUMG)
            CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,ZREALBUF(1,IFIELM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFIELD)=ZREALBUF(J,IFIELM)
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
          JNUMG=INUMG-NBSOUT
!  Send grid point field
          IF (NAGDIO(1,JNUMG) /= MYPROC) THEN
            IOPROC=NAGDIO(1,JNUMG)
            CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,ZREALBUF(1,IFIELM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFIELD)=ZREALBUF(J,IFIELM)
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
          JNUMG=INUMG-NBSOUT
!  Send grid point field
          IF (NAGDIO(1,JNUMG) /= MYPROC) THEN
            IOPROC=NAGDIO(1,JNUMG)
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
          JNUMG=INUMG-NBSOUT
!  Send grid point field
          IF (NAGDIO(1,JNUMG) /= MYPROC) THEN
            IOPROC=NAGDIO(1,JNUMG)
            CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,ZREALBUF(1,IFIELM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFIELD)=ZREALBUF(J,IFIELM)
            ENDDO
          ENDIF
        ENDIF
      ENDIF
    ENDDO

  ENDDO

ELSE

  WRITE(UNIT=NULOUT,FMT='(A)')'!!!! SURFACE FIELDS NOT WRITTEN'

ENDIF   ! IF(LRSUP.AND.(LMPHYS.OR.LEPHYS) ...


NBGOUT=JNUMG   ! used in diwrgrid and wrdisfa


! RECEPTION ET ECRITURE DES CHAMPS

IF (MYPROC <= NSTROUT) THEN
  CALL FAVEUR(IREP,NTRJSH,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL)
  INGRIG=0

  IF(LELAM.AND.(NGRSP==0))THEN
     INGRIB=NGRSP
     CALL FAGOTE(IREP,NTRJSH,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL)
  ENDIF
ENDIF

DO IFLD=1,NBSOUT
  IF (NASPIO(1,IFLD) == MYPROC) THEN
!  Recv spectral field and write it
    IOPROC=NASPIO(1,IFLD)
    IF (ILEV(IFLD) == 0) THEN
      IBSETV=NBSETSP
    ELSE
      IBSETV=NBSETLEV(ILEV(IFLD))
    ENDIF
    CALL DIWRSPE0(IOPROC,IBSETV,1,1,NSPEC2G,1,NPOSSP,NPRTRW,ZSPECG(1,IFLD))
    CALL SPREORD(1,ZDATA,ZSPECG(1,IFLD),.FALSE.)
    IF (CLTYP(IFLD) == 'SPECSURF'.AND.CLPARA(IFLD) == 'GEOPOTENTIEL') THEN
      CALL FAGOTE(IREP,NTRJSH,INGRIG,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL)
    ENDIF
    CALL FACOND (IREP,NTRJSH,CLTYP(IFLD),ILEV(IFLD),CLPARA(IFLD),&
     &ZDATA,.TRUE.,CLNOMA(IFLD),ILNOMA(IFLD),&
     &ZVALCO(1,IFLD),ILONGD(IFLD))
    IF (MYPROC /= 1)&
     &CALL DICOMOUT(CLNOMA(IFLD),ILNOMA(IFLD),ZVALCO(1,IFLD),&
     &ILONGD(IFLD),JDIM,IFLD,NBSOUT)
    IF (CLTYP(IFLD) == 'SPECSURF'.AND.CLPARA(IFLD) == 'GEOPOTENTIEL') THEN
      CALL FAGOTE(IREP,NTRJSH,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL)
    ENDIF
    IF(LOUTPUT)&
     &WRITE(NULOUT,'(2X,A,A,I3.3,'' WRITTEN TO ARPEGE FILE '')')&
     &CLTYP(IFLD),CLPARA(IFLD),ILEV(IFLD)
  ENDIF
ENDDO

IF (MYPROC == 1) THEN
  DO IFL=1,NBSOUT
    IF (NASPIO(1,IFL) /= 1)&
     &CALL DICOMOUT(CLNOMA(IFL),ILNOMA(IFL),ZVALCO(1,IFL),&
     &ILONGD(IFL),JDIM,IFL,NBSOUT)
    CLLNOM=CLNOMA(IFL)
    ZZVALCO=_ZERO_
    ZZVALCO(1:ILONGD(IFL))=ZVALCO(1:ILONGD(IFL),IFL)
    CALL FAISAN (IREP,NTRJSH,CLLNOM(1:ILNOMA(IFL)),ZZVALCO,ILONGD(IFL))
  ENDDO
ENDIF

DO IFLD=1,NBGOUT
  JFLD=NBSOUT+IFLD
  IF (NAGDIO(1,IFLD) == MYPROC) THEN
!  Recv grid point field and write it
    IOPROC=NAGDIO(1,JFLD-NBSOUT)
    CALL DIWRGRID(IOPROC,JFLD,1,IDIMG,ZREALG(1,IFLD))
    CALL FACOND (IREP,NTRJSH,CLTYP(JFLD),1,CLPARA(JFLD),&
     &ZREALG(1,IFLD),.FALSE.,CLNOMA(IFLD),ILNOMA(IFLD),&
     &ZVALCO(1,IFLD),ILONGD(IFLD))
    IF (MYPROC /= 1)&
     &CALL DICOMOUT(CLNOMA(IFLD),ILNOMA(IFLD),ZVALCO(1,IFLD),&
     &ILONGD(IFLD),JDIM,IFLD+3000,NBGOUT)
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
   CALL WRGRIDUA(IREP)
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
