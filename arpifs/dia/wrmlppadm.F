      SUBROUTINE WRMLPPADM(CDCONF)


      USE YOMLUN   , ONLY : NULOUT   ,NTRJSH   ,NULHWF
      USE YOMCT0   , ONLY : NCONF    ,LCOORD   ,LNHDYN   ,LOBSC1   ,
     &            LFBDAP   ,LOUTPUT  ,LRPLANE  ,LCANARI
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDIM   , ONLY : NDGLG    ,NDGSAL   ,NDGENL   ,NDLON    ,
     &            NFLEVL   ,NFLEVG   ,NFTHER   ,NFPASS   ,NPROMA   ,
     &            NSPEC2G  ,NSPEC2   ,LGPUA    ,LSPQ     ,LSPL     ,
     &            LSPI     ,NSEFRE   ,NFGPUA
      USE YOMGC    , ONLY : GM
      USE YOMDPHY  , ONLY : NGP      ,NGPP     ,NVOC     ,NVSO     ,
     &            NVEG     ,NVSC     ,NVSG     ,NVRS     ,NVXP2    ,
     &            NCOC     ,NCSS     ,NCSV     ,NCSN     ,NVSF     ,
     &            NVCLIP   ,NVCLIV   ,NVDIAG   ,NVCAN
      USE YOMLAP   , ONLY : NVALUE   ,RLAPDI   ,RLAPIN
      USE YOMVV1   , ONLY : VVP00
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPHV     ,SPSPD    ,
     &            SPSVD    ,SPSV     ,SPSP     ,SP5SP    ,SPOR
      USE YOMMP    , ONLY : MYPROC   ,MYSETA   ,MYSETB   ,NPTRLL   ,
     &            MYLEVS   ,NSTA     ,NONL     ,NBSETSP  ,NPTRFLOFF,
     &            NSTROUT
      USE YOMMPG   , ONLY : NPOSSP
      USE YOMDYN   , ONLY : SIDELP   ,SITLAF   ,SIDPHI   ,NLOSP
      USE YOMPHY   , ONLY : LMPHYS   ,LSOLV
      USE YOEPHY   , ONLY : LEPHYS
      USE YOMOP    , ONLY : NASPIO   ,NAGDIO   ,MAXFIELD ,NBGOUT   ,
     &            NBSOUT   ,CFNHWF
      USE YOMGEM   , ONLY : NSTAGP   ,NGPTOT   ,NBDYSZ
      USE YOMVAR   , ONLY : LTWGRA
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMPHYDS , ONLY : COCEAN   ,CSOILB   ,CVEGET   ,CSNOWC   ,
     &            CSNOWG   ,CRESVR   ,CVARSF   ,CVCLIP   ,CVCLIV   ,
     &            CVDIAG   ,CCANRI   ,NFLDPTP
      USE YOMPPC   , ONLY : LRMLP    ,LRSUP
      USE YOMXFU   , ONLY : LXFU
      USE YOMCFU   , ONLY : LCUMFU
      USE YOMMCC   , ONLY : LMCC01
      USE YOMSENS  , ONLY : LGRVOL
      USE YOMIOS   , ONLY : NEXPBGP  ,NPCKFGP  ,NIOGPP
      USE YOMNMIA  , ONLY : LINITER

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
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - removal of argument .FALSE. in 'CALL SPEREESM'.
!         - removal of the last argument (.FALSE.) in 'CALL DIWRGRID'.
!        Modified 98-09-07 D. Giard (save grid-point fields - finalisation)
!        Modified 98-09-10 C. Fischer change name of passive tracers
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

      CHARACTER*1 CDCONF
      CHARACTER CLFFIC*20,CLR1*5
      CHARACTER CLR2*4
      CHARACTER CLASS*19
      CHARACTER CLINC*4
      CHARACTER*16 CLPARA(MAXFIELD)
      CHARACTER*8  CLTYP(MAXFIELD)
      INTEGER      ILEV(MAXFIELD)
      CHARACTER*16 CLHER(NFTHER)
      REAL, ALLOCATABLE :: ZREALBUF(:,:)
      REAL, ALLOCATABLE :: ZREALG(:,:)
      REAL, ALLOCATABLE :: ZVALCO(:,:)
      INTEGER, ALLOCATABLE :: ILNOMA(:)
      INTEGER, ALLOCATABLE :: ILONGD(:)
      CHARACTER, ALLOCATABLE :: CLNOMA*(16)(:)
      CHARACTER*(16) CLLNOM
      CHARACTER*(16) CLLNOM1
      CHARACTER CLLNOM2*(16)
      CHARACTER CLLNOM3*(16)
      REAL ZZVALCO(NDLON*(NDGLG+2)+2)
      REAL ZSPECBUF(NSPEC2)
      REAL ZSPECG(NSPEC2G,2+NFLEVG*(2+NFPASS+NFTHER))
      REAL ZGDSP(NBDYSZ),ZGDSP5(NBDYSZ)
      REAL ZDATA(NSEFRE)
      REAL, ALLOCATABLE :: ZGP(:,:)

      INTERFACE
#include "sc2rdg.h"
      END INTERFACE 
           
!     ------------------------------------------------------------------
!*       1.    PREPARATIONS.
!              ------------

      IMAXFL=NGPP+NVSF+NVCLIP+NVCLIV+NVDIAG
      IMAXFLSGP=IMAXFL+2+NFLEVG*(2+NFPASS+NFTHER)+3
      ALLOCATE (ZREALBUF(NGPTOT,IMAXFL))
      ALLOCATE (ZREALG(NDLON*(NDGLG+2),IMAXFL))
      ALLOCATE (ZVALCO(NDLON*(NDGLG+2)+2,IMAXFLSGP))
      ALLOCATE (ILNOMA(IMAXFLSGP))
      ALLOCATE (ILONGD(IMAXFLSGP))
      ALLOCATE (CLNOMA(IMAXFLSGP))

      IF(LOUTPUT) WRITE(NULOUT,*) 'WRMLPPADM NSTEP=',NSTEP

      CALL SUARPIO(2)

      CALL INIFAOUT(IINC,CDCONF)

      INUML=0
      INUMG=0
      CLNOMA=""
      ZVALCO=0.
      JDIM=2+NDLON*(NDGLG+2)

!     ------------------------------------------------------------
!*       2.    SEND SPECTRAL DATA ON MODEL LEVELS.
!              ----------------------------------

      IF(LRMLP.AND.(.NOT.LINITER).AND.
     &   (CDCONF.EQ.'A').OR.(CDCONF.EQ.'F').OR.
     &   (CDCONF.EQ.'D').OR.(CDCONF.EQ.'J')) THEN

!*       2.2   CODE AND SEND OUT VORTICITY.

        IF(LOUTPUT) WRITE(NULOUT,*) 'WRMLPPADM : VORTICITY'
        INUML=INUMG+NPTRLL(MYSETB)-1
        DO JLEV=1,NFLEVL
          JLEVG=NPTRLL(MYSETB)+JLEV-1
          INUML=INUML+1
          IF(.NOT.LTWGRA)THEN
            DO JNM=1,NSPEC2
              ZSPECBUF(JNM)=SPVOR(JLEV,JNM)*RLAPIN(NVALUE(JNM))
            ENDDO
          ELSE
!          Write gradient w.r.t input variables
            ZWGHT=1.
            IF(LGRVOL) ZWGHT=1./SIDELP(MYLEVS(JLEV))
            DO JNM=1,NSPEC2
              ZSPECBUF(JNM)=SPVOR(JLEV,JNM)*RLAPDI(NVALUE(JNM))*ZWGHT
            ENDDO
          ENDIF
!  Send spectral fields
          IF (NASPIO(1,INUML).NE.MYPROC) THEN
            IOPROC=NASPIO(1,INUML)
            CALL DIWRSPE(IOPROC,INUML,0,JLEVG,NSPEC2,ZSPECBUF)
          ELSE
            IND=1
            DO JSP=NPOSSP(MYSETA),NPOSSP(MYSETA+1)-1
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

!*       2.3   CODE AND SEND OUT DIVERGENCE.

        IF(LOUTPUT) WRITE(NULOUT,*) 'WRMLPPADM : DIVERGENCE'
        INUML=INUMG+NPTRLL(MYSETB)-1
        DO JLEV=1,NFLEVL
          JLEVG=NPTRLL(MYSETB)+JLEV-1
          INUML=INUML+1
          IF(.NOT.LTWGRA)THEN
            DO JNM=1,NSPEC2
              ZSPECBUF(JNM)=SPDIV(JLEV,JNM)*RLAPIN(NVALUE(JNM))
            ENDDO
          ELSE
!          Write gradient w.r.t input variables
            ZWGHT=1.
            IF(LGRVOL) ZWGHT=1./SIDELP(MYLEVS(JLEV))
            DO JNM=1,NSPEC2
              ZSPECBUF(JNM)=SPDIV(JLEV,JNM)*RLAPDI(NVALUE(JNM))*ZWGHT
            ENDDO
          ENDIF
!  Send spectral fields
          IF (NASPIO(1,INUML).NE.MYPROC) THEN
            IOPROC=NASPIO(1,INUML)
            CALL DIWRSPE(IOPROC,INUML,0,JLEVG,NSPEC2,ZSPECBUF)
          ELSE
            IND=1
            DO JSP=NPOSSP(MYSETA),NPOSSP(MYSETA+1)-1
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

!*    2.4   CODE AND SEND OUT THERMODYNAMIC VARIABLES.

        IF(LNHDYN) THEN
          DO JLEV=1,NFLEVL
            IF(.NOT.LTWGRA)THEN
              DO JJ=1,NSPEC2
                SPSPD(JLEV,JJ)=SPSPD(JLEV,JJ)*SITLAF(JLEV)
                SPSVD(JLEV,JJ)=SPSVD(JLEV,JJ)*SIDPHI(JLEV)
              ENDDO
            ELSE
!             Write radient w.r.t input variables
              ZWGHT=1.
              IF(LGRVOL) ZWGHT=1./SIDELP(MYLEVS(JLEV))
              DO JJ=1,NSPEC2
                SPSPD(JLEV,JJ)=SPSPD(JLEV,JJ)/SITLAF(JLEV)*ZWGHT
                SPSVD(JLEV,JJ)=SPSVD(JLEV,JJ)/SIDPHI(JLEV)*ZWGHT
              ENDDO
            ENDIF
          ENDDO
        ENDIF

        IFTHER=0
        IF (NFTHER.GE.1) THEN
          IFTHER=IFTHER+1
          CLHER(IFTHER)='TEMPERATURE     '
          IF (LSPQ) THEN
            IFTHER=IFTHER+1
            CLHER(IFTHER)='HUMI.SPECIFIQUE '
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
            IFTHER=IFTHER+1
            CLHER(IFTHER)='VERTIC.DIVERGENC'
          ENDIF
          IF (IFTHER.LT.NFTHER) THEN
            DO JVAR=IFTHER+1,NFTHER
              WRITE(UNIT=CLHER(IFTHER),FMT='(''THERMODY'',I4.4)') JVAR
            ENDDO
          ENDIF
        ENDIF

        DO JVAR=1,NFTHER

          IF(LOUTPUT) WRITE(NULOUT,*) 
     &          'WRMLPPADM : THERMODYNAMIC VARIABLE ',JVAR
          INUML=INUMG+NPTRLL(MYSETB)-1
          DO JLEV=1,NFLEVL
            JLEVG=NPTRLL(MYSETB)+JLEV-1
            INUML=INUML+1
            ZWGHT=1.
            IF(LTWGRA.AND.LGRVOL) ZWGHT=1./SIDELP(MYLEVS(JLEV))
            DO JSP=1,NSPEC2
              ZSPECBUF(JSP)=SPHV(JLEV,JSP,JVAR)*ZWGHT
            ENDDO
!  Send spectral fields
            IF (NASPIO(1,INUML).NE.MYPROC) THEN
              IOPROC=NASPIO(1,INUML)
              CALL DIWRSPE(IOPROC,INUML,0,JLEVG,NSPEC2,ZSPECBUF)
            ELSE
              IND=1
              DO JSP=NPOSSP(MYSETA),NPOSSP(MYSETA+1)-1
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

        ENDDO   ! JVAR

!*       2.5   CODE AND SEND OUT SURFACE PRESSURE.

        IF(LOUTPUT) WRITE(NULOUT,*) 'WRMLPPADM : SURFACE PRESSURE'

        IF (MYSETB.EQ.NBSETSP) THEN

          ZSPECBUF(1:NSPEC2)=SPSP(1:NSPEC2)

          IF(LTWGRA.AND.(NLOSP.NE.1))THEN
!           Write gradient w.r.t. surface pressure
!           dJ/dps=dJ/(ps.dLogps)
            WRITE(NULOUT,*) ' CONVERTING GRAD/LOGSP INTO GRAD/SP'
            CALL SPEREEDM(1,1,ZSPECBUF,ZGDSP)
            IF(NCONF/100.NE.1)THEN
              ZSPECBUF(1:NSPEC2)=SP5SP(1:NSPEC2)
              CALL SPEREEDM(1,1,ZSPECBUF,ZGDSP5)
            ELSE
!             In variational, SP5SP is corrupted by COSJC and COSJG
!             Use approximate Ps=1015hPa
              DO JGL=NDGSAL,NDGENL
                IROF=NSTAGP(JGL)
                DO JLON=NSTA(NPTRFLOFF+JGL,MYSETB),NSTA(NPTRFLOFF+JGL,
     &                    MYSETB)+NONL(NPTRFLOFF+JGL,MYSETB)-1
                  IROF=IROF+1
                  ZGDSP5(IROF)=LOG(VVP00)
                ENDDO
              ENDDO
            ENDIF
            DO JGL=NDGSAL,NDGENL
              IROF=NSTAGP(JGL)
              DO JLON=NSTA(NPTRFLOFF+JGL,MYSETB),NSTA(NPTRFLOFF+JGL,
     &                  MYSETB)+NONL(NPTRFLOFF+JGL,MYSETB)-1
                IROF=IROF+1
                ZGDSP(IROF)=ZGDSP(IROF)/EXP(ZGDSP5(IROF))
              ENDDO
            ENDDO
            CALL REESPEDM(1,1,ZSPECBUF,ZGDSP)
          ENDIF
!  Send spectral fields
          INUML=INUML+1
          IF (NASPIO(1,INUML).NE.MYPROC) THEN
            IOPROC=NASPIO(1,INUML)
            CALL DIWRSPE(IOPROC,INUML,0,0,NSPEC2,ZSPECBUF)
          ELSE
            IND=1
            DO JSP=NPOSSP(MYSETA),NPOSSP(MYSETA+1)-1
              ZSPECG(JSP,INUML)=ZSPECBUF(IND)
              IND=IND+1
            ENDDO
          ENDIF

        ENDIF   ! MYSETB.EQ.NBSETSP

        INUMG=INUMG+1
        CLTYP(INUMG)='SURF    '
        CLPARA(INUMG)='PRESSION        '
        ILEV(INUMG)=0

!*       2.6   CODE AND SEND OUT OROGRAPHY.

        IF(LOUTPUT) WRITE(NULOUT,*) 'WRMLPPADM : OROGRAPHY'
        INUML=INUMG+1
!  Send spectral fields
        IF (NASPIO(1,INUML).NE.MYPROC) THEN
          IOPROC=NASPIO(1,INUML)
          ZSPECBUF(1:NSPEC2)=SPOR(1:NSPEC2)
          CALL DIWRSPE(IOPROC,INUML,0,0,NSPEC2,ZSPECBUF)
        ELSE
          IND=1
          DO JSP=NPOSSP(MYSETA),NPOSSP(MYSETA+1)-1
            ZSPECG(JSP,INUML)=SPOR(IND)
            IND=IND+1
          ENDDO
        ENDIF

        INUMG=INUMG+1
        CLTYP(INUMG)='SPECSURF'
        CLPARA(INUMG)='GEOPOTENTIEL'
        ILEV(INUMG)=0

!*       2.7   CODE AND SEND OUT SCALAR VARIABLES.

        DO JVAR=1,NFPASS

          IF(LOUTPUT) WRITE(NULOUT,*) 'WRMLPPADM : SCALAR  ',JVAR
          WRITE(UNIT=CLASS,FMT='(''#'',I3.3,''.SCALAR '')') JVAR
          INUML=INUMG+NPTRLL(MYSETB)-1
          DO JLEV=1,NFLEVL
            JLEVG=NPTRLL(MYSETB)+JLEV-1
            INUML=INUML+1
            ZWGHT=1.
            IF(LTWGRA.AND.LGRVOL) ZWGHT=1./SIDELP(MYLEVS(JLEV))
            DO JSP=1,NSPEC2
              ZSPECBUF(JSP)=SPSV(JLEV,JSP,JVAR)
            ENDDO
!  Send spectral fields
            IF (NASPIO(1,INUML).NE.MYPROC) THEN
              IOPROC=NASPIO(1,INUML)
              CALL DIWRSPE(IOPROC,INUML,0,JLEVG,NSPEC2,ZSPECBUF)
            ELSE
              IND=1
              DO JSP=NPOSSP(MYSETA),NPOSSP(MYSETA+1)-1
                ZSPECG(JSP,INUML)=ZSPECBUF(IND)
                IND=IND+1
              ENDDO
            ENDIF
          ENDDO

          DO JLEV=1,NFLEVG
            INUMG=INUMG+1
            CLTYP(INUMG)='S       '
            CLPARA(INUMG)=CLASS
            ILEV(INUMG)=JLEV
          ENDDO

        ENDDO   ! JVAR

        NBSOUT=INUMG   ! used in diwrgrid and wrdisfa

      ENDIF   ! LRMLP.AND. ...

!     ------------------------------------------------------------
!*       4.0   SEND OUT GRID POINT FIELDS.
!              --------------------------

      IF (LRSUP.AND.(LMPHYS.OR.LEPHYS).AND.
     &          (CDCONF.EQ.'A'.OR.CDCONF.EQ.'F'.OR.
     &          CDCONF.EQ.'P'.OR.CDCONF.EQ.'X')
     &         .OR.LOBSC1
     &         .OR.NCONF.EQ.151
     &         .OR.NCONF.EQ.131.OR.NCONF.EQ.101) THEN
        ALLOCATE (ZGP(NPROMA,MAX(NGP,NFGPUA)))

!*       4.1   COPY FROM NPROMA FORMAT TO FIELD FORMAT

        IFIELDST=IMAXFL
        IFLDSCH=IMAXFL
        ICHUNKS=1

        IJUMP=MIN(NGPTOT,NPROMA)

        IDIMG=NDLON*(NDGLG+2)

        IPCT=1

        DO JCH=1,ICHUNKS

          IBF=(JCH-1)*IFLDSCH+1
          IEF=MIN(JCH*IFLDSCH,IFIELDST)
          INF=IEF-IBF+1
          ZREALBUF=0.
          
          IFIELM=0
          DO JF=IBF,IEF
            II=0
            IFIELM=IFIELM+1
            DO IST=1,NGPTOT,IJUMP
              IEND=MIN(IST+IJUMP-1,NGPTOT)
              ISKIP=IEND-IST+1
              DO J=IST,IEND
                IINDEX=II*IJUMP+(NFLDPTP(JF)-1)*ISKIP+J-IST+1
                ZREALBUF(J,IFIELM)=GPPBUF(IINDEX)
              ENDDO
              II=II+NGP
            ENDDO
          ENDDO

!*       4.3   SEND PROGNOSTIC FIELDS

          IFIELD=0
          IFIELM1=0

          DO JC=1,NCOC
            DO JV=1,NVOC
              IFIELD=IFIELD+1
              IF(IFIELD.GE.IBF.AND.IFIELD.LE.IEF) THEN
                IFIELM=IFIELD-IBF+1
                IF(COCEAN(JC,JV).NE.'                ') THEN
                  INUMG=INUMG+1
                  CLTYP(INUMG)=COCEAN(JC,JV)(1:4)
                  CLPARA(INUMG)=COCEAN(JC,JV)(5:)
                  ILEV(INUMG)=0
                  JNUMG=INUMG-NBSOUT
!  Send grid point field
                  IF (NAGDIO(1,JNUMG).NE.MYPROC) THEN
                    IOPROC=NAGDIO(1,JNUMG)
                    CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,
     &                            ZREALBUF(1,IFIELM))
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
              IF(IFIELD.GE.IBF.AND.IFIELD.LE.IEF) THEN
                IFIELM=IFIELD-IBF+1
                IF(CSOILB(JC,JV).NE.'                ') THEN
                  INUMG=INUMG+1
                  CLTYP(INUMG)=CSOILB(JC,JV)(1:4)
                  CLPARA(INUMG)=CSOILB(JC,JV)(5:)
                  ILEV(INUMG)=0
                  JNUMG=INUMG-NBSOUT
!  Send grid point field
                  IF (NAGDIO(1,JNUMG).NE.MYPROC) THEN
                    IOPROC=NAGDIO(1,JNUMG)
                    CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,
     &                            ZREALBUF(1,IFIELM))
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
              IF(IFIELD.GE.IBF.AND.IFIELD.LE.IEF) THEN
                IFIELM=IFIELD-IBF+1
                IF(CVEGET(JC,JV).NE.'                ') THEN
                  INUMG=INUMG+1
                  CLTYP(INUMG)=CVEGET(JC,JV)(1:4)
                  CLPARA(INUMG)=CVEGET(JC,JV)(5:)
                  ILEV(INUMG)=0
                  JNUMG=INUMG-NBSOUT
!  Send grid point field
                  IF (NAGDIO(1,JNUMG).NE.MYPROC) THEN
                    IOPROC=NAGDIO(1,JNUMG)
                    CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,
     &                            ZREALBUF(1,IFIELM))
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
              IF(IFIELD.GE.IBF.AND.IFIELD.LE.IEF) THEN
                IFIELM=IFIELD-IBF+1
                IF(CSNOWC(JC,JV).NE.'                ') THEN
                  INUMG=INUMG+1
                  CLTYP(INUMG)=CSNOWC(JC,JV)(1:4)
                  CLPARA(INUMG)=CSNOWC(JC,JV)(5:)
                  ILEV(INUMG)=0
                  JNUMG=INUMG-NBSOUT
!  Send grid point field
                  IF (NAGDIO(1,JNUMG).NE.MYPROC) THEN
                    IOPROC=NAGDIO(1,JNUMG)
                    CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,
     &                            ZREALBUF(1,IFIELM))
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
            IF(IFIELD.GE.IBF.AND.IFIELD.LE.IEF) THEN
              IFIELM=IFIELD-IBF+1
              IF(CSNOWG(JV).NE.'                ') THEN
                INUMG=INUMG+1
                CLTYP(INUMG)=CSNOWG(JV)(1:4)
                CLPARA(INUMG)=CSNOWG(JV)(5:)
                ILEV(INUMG)=0
                JNUMG=INUMG-NBSOUT
!  Send grid point field
                IF (NAGDIO(1,JNUMG).NE.MYPROC) THEN
                    IOPROC=NAGDIO(1,JNUMG)
                  CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,
     &                          ZREALBUF(1,IFIELM))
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
            IF(IFIELD.GE.IBF.AND.IFIELD.LE.IEF) THEN
              IFIELM=IFIELD-IBF+1
              IF(CRESVR(JV).NE.'                ') THEN
                INUMG=INUMG+1
                CLTYP(INUMG)=CRESVR(JV)(1:4)
                CLPARA(INUMG)=CRESVR(JV)(5:)
                ILEV(INUMG)=0
                JNUMG=INUMG-NBSOUT
!  Send grid point field
                IF (NAGDIO(1,JNUMG).NE.MYPROC) THEN
                  IOPROC=NAGDIO(1,JNUMG)
                  CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,
     &                          ZREALBUF(1,IFIELM))
                ELSE
                  DO J=1,NGPTOT
                    ZREALG(J,IFIELD)=ZREALBUF(J,IFIELM)
                  ENDDO
                ENDIF
              ENDIF
            ENDIF
          ENDDO
          IFIELM1=IFIELM1+NVXP2

          IF (LCANARI.AND.LSOLV) THEN
            IFISBA=5
          ELSE
            IFISBA=0
          ENDIF
          IFCAN=NVCAN-IFISBA
          DO JC=1,IFCAN
            IF(IFIELD.GE.IBF.AND.IFIELD.LE.IEF) THEN
              IF(CCANRI(JC).NE.'                ') THEN
                IF(CCANRI(JC).NE.'SURFANALYSISMASK'.AND.
     &             CCANRI(JC).NE.'CLSINCR.HUMI2M  '     ) THEN
                  INUMG=INUMG+1
                  IFIELD=IFIELD+1
                  IFIELM=IFIELD-IBF+1+IFIELM1
                  CLTYP(INUMG)=CCANRI(JC)(1:4)
                  CLPARA(INUMG)=CCANRI(JC)(5:)
                  ILEV(INUMG)=0
                  JNUMG=INUMG-NBSOUT
                  IF (LRPLANE) THEN
                    IF (CCANRI(JC).EQ.'CLSVENT.ZONAL   '.OR.
     &                  CCANRI(JC).EQ.'CLSVENT.MERIDIEN'    ) 
     &                    ZREALBUF(:,IFIELM)=ZREALBUF(:,IFIELM)*GM(:)
                  ENDIF
!  Send grid point field
                  IF (NAGDIO(1,JNUMG).NE.MYPROC) THEN
                    IOPROC=NAGDIO(1,JNUMG)
                    CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,
     &                            ZREALBUF(1,IFIELM))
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

!*       4.4   SEND CLIMATOLOGICAL FIELDS

          DO JV=1,NVSF
            IFIELD=IFIELD+1
            IF(IFIELD.GE.IBF.AND.IFIELD.LE.IEF) THEN
              IFIELM=IFIELD-IBF+1+IFIELM1
              IF(CVARSF(JV).NE.'                '.AND..NOT.LMCC01) THEN
                INUMG=INUMG+1
                CLTYP(INUMG)=CVARSF(JV)(1:4)
                CLPARA(INUMG)=CVARSF(JV)(5:)
                ILEV(INUMG)=0
                JNUMG=INUMG-NBSOUT
!  Send grid point field
                IF (NAGDIO(1,JNUMG).NE.MYPROC) THEN
                  IOPROC=NAGDIO(1,JNUMG)
                  CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,
     &                          ZREALBUF(1,IFIELM))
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
            IF(IFIELD.GE.IBF.AND.IFIELD.LE.IEF) THEN
              IFIELM=IFIELD-IBF+1+IFIELM1
              IF(CVCLIP(JV).NE.'                '.AND..NOT.LMCC01) THEN
                INUMG=INUMG+1
                CLTYP(INUMG)=CVCLIP(JV)(1:4)
                CLPARA(INUMG)=CVCLIP(JV)(5:)
                ILEV(INUMG)=0
                JNUMG=INUMG-NBSOUT
!  Send grid point field
                IF (NAGDIO(1,JNUMG).NE.MYPROC) THEN
                  IOPROC=NAGDIO(1,JNUMG)
                  CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,
     &                          ZREALBUF(1,IFIELM))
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
            IF(IFIELD.GE.IBF.AND.IFIELD.LE.IEF) THEN
              IFIELM=IFIELD-IBF+1+IFIELM1
              IF(CVCLIV(JV).NE.'                '.AND..NOT.LMCC01) THEN
                INUMG=INUMG+1
                CLTYP(INUMG)=CVCLIV(JV)(1:4)
                CLPARA(INUMG)=CVCLIV(JV)(5:)
                ILEV(INUMG)=0
                JNUMG=INUMG-NBSOUT
!  Send grid point field
                IF (NAGDIO(1,JNUMG).NE.MYPROC) THEN
                  IOPROC=NAGDIO(1,JNUMG)
                  CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,
     &                          ZREALBUF(1,IFIELM))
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
            IF(IFIELD.GE.IBF.AND.IFIELD.LE.IEF) THEN
              IFIELM=IFIELD-IBF+1+IFIELM1
              IF(CVDIAG(JV).NE.'                ') THEN
                INUMG=INUMG+1
                CLTYP(INUMG)=CVDIAG(JV)(1:4)
                CLPARA(INUMG)=CVDIAG(JV)(5:)
                ILEV(INUMG)=0
                JNUMG=INUMG-NBSOUT
!  Send grid point field
                IF (NAGDIO(1,JNUMG).NE.MYPROC) THEN
                  IOPROC=NAGDIO(1,JNUMG)
                  CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,
     &                          ZREALBUF(1,IFIELM))
                ELSE
                  DO J=1,NGPTOT
                    ZREALG(J,IFIELD)=ZREALBUF(J,IFIELM)
                  ENDDO
                ENDIF
              ENDIF
            ENDIF
          ENDDO

        ENDDO

        IF (ALLOCATED(ZGP)) DEALLOCATE(ZGP)

      ELSE
        WRITE(UNIT=NULOUT,FMT='(A)')
     &        ' WARNING !!!!!! SURFACE FIELDS NOT WRITTEN '
      ENDIF   ! LRSUP.AND. ...

      NBGOUT=JNUMG   ! used in diwrgrid and wrdisfa

      INUMTOT=NBSOUT+NBGOUT

! RECEPTION ET ECRITURE DES CHAMPS

      IF (MYPROC.LE.NSTROUT) THEN
        CALL FAVEUR(IREP,NTRJSH,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,
     &   IDMOPL) 
        INGRIG=0
      ENDIF
      DO IFLD=1,NBSOUT
        IF (NASPIO(1,IFLD).EQ.MYPROC) THEN
!  Recv spectral field and write it
          IOPROC=NASPIO(1,IFLD)
          CALL DIWRSPE(IOPROC,IFLD,1,ILEV(IFLD),NSPEC2G,ZSPECG(1,IFLD))
          CALL SPREORD(1,ZDATA,ZSPECG(1,IFLD),.FALSE.)
          IF (CLTYP(IFLD).EQ.'SPECSURF'.AND.
     &     CLPARA(IFLD).EQ.'GEOPOTENTIEL') THEN
            CALL FAGOTE(IREP,NTRJSH,INGRIG,INBPDG,INBCSP,ISTRON,IPUILA,
     &       IDMOPL)
          ENDIF
          CALL FACOND (IREP,NTRJSH,CLTYP(IFLD),ILEV(IFLD),CLPARA(IFLD),
     &                 ZDATA,.TRUE.,CLNOMA(IFLD),ILNOMA(IFLD),
     &                 ZVALCO(1,IFLD),ILONGD(IFLD))
          IF (MYPROC.NE.1)
     &    CALL DICOMOUT(CLNOMA(IFLD),ILNOMA(IFLD),ZVALCO(1,IFLD),
     &               ILONGD(IFLD),JDIM,IFLD)
          IF (CLTYP(IFLD).EQ.'SPECSURF'.AND.
     &     CLPARA(IFLD).EQ.'GEOPOTENTIEL') THEN
            CALL FAGOTE(IREP,NTRJSH,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,
     &       IDMOPL)
          ENDIF
          IF(LOUTPUT) 
     &      WRITE(NULOUT,'(2X,A,A,I3.3,'' WRITTEN TO ARPEGE FILE '')')
     &      CLTYP(IFLD),CLPARA(IFLD),ILEV(IFLD)
        ENDIF
      ENDDO

      IF (MYPROC.EQ.1) THEN
        DO IFL=1,NBSOUT
          IF (NASPIO(1,IFL).NE.1)
     &    CALL DICOMOUT(CLNOMA(IFL),ILNOMA(IFL),ZVALCO(1,IFL),
     &                  ILONGD(IFL),JDIM,IFL)
          CLLNOM=CLNOMA(IFL)
          ZZVALCO=0.
          ZZVALCO(1:ILONGD(IFL))=ZVALCO(1:ILONGD(IFL),IFL)
          CALL FAISAN (IREP,NTRJSH,CLLNOM(1:ILNOMA(IFL)),
     &                 ZZVALCO,ILONGD(IFL))
cjfe &                 ZVALCO(1,IFL),ILONGD(IFL))
        ENDDO
      ENDIF

      DO IFLD=1,NBGOUT
        JFLD=NBSOUT+IFLD
        IF (NAGDIO(1,IFLD).EQ.MYPROC) THEN
!  Recv grid point field and write it
          IOPROC=NAGDIO(1,JFLD-NBSOUT)
          CALL DIWRGRID(IOPROC,JFLD,1,IDIMG,ZREALG(1,IFLD))
          CALL FACOND (IREP,NTRJSH,CLTYP(JFLD),1,CLPARA(JFLD),
     &                 ZREALG(1,IFLD),.FALSE.,CLNOMA(IFLD),ILNOMA(IFLD),
     &                 ZVALCO(1,IFLD),ILONGD(IFLD))
          IF (MYPROC.NE.1)
     &    CALL DICOMOUT(CLNOMA(IFLD),ILNOMA(IFLD),ZVALCO(1,IFLD),
     &           ILONGD(IFLD),JDIM,IFLD+3000)
          IF(LOUTPUT)
     &      WRITE(NULOUT,'(2X,A,A,I3.3,'' WRITTEN TO ARPEGE FILE '')')
     &      CLTYP(JFLD),CLPARA(JFLD),ILEV(JFLD)
        ENDIF
      ENDDO

      IF (MYPROC.EQ.1) THEN
        DO IFL=1,NBGOUT
          IF (NAGDIO(1,IFL).NE.1)
     &    CALL DICOMOUT(CLNOMA(IFL),ILNOMA(IFL),ZVALCO(1,IFL),
     &                  ILONGD(IFL),JDIM,IFL+3000)
          CLLNOM=CLNOMA(IFL)
          ZZVALCO=0.
          ZZVALCO(1:ILONGD(IFL))=ZVALCO(1:ILONGD(IFL),IFL)
          CALL FAISAN (IREP,NTRJSH,CLLNOM(1:ILNOMA(IFL)),
     &                 ZZVALCO,ILONGD(IFL))
cjfe &                 ZVALCO(1,IFL),ILONGD(IFL))
        ENDDO
      ENDIF

      DEALLOCATE (ZVALCO)
      DEALLOCATE (ILNOMA)
      DEALLOCATE (ILONGD)
      DEALLOCATE (CLNOMA)
!      -----------------------------------------------------------
!*       5.    WRITE OUT UPPER AIR GRID POINT FIELDS.
!              -------------------------------------

      IF (LGPUA) THEN
        CALL ABOR1('WRMLPPADM : LGPUA NOT YET IMPLEMENTED ')
      ENDIF

!     ------------------------------------------------------------------
!*       7.    WRITE INSTANTANEOUS DIAGNOSTICS.
!              -------------------------------

      IF (LXFU.AND.LFBDAP.AND.
     &    (CDCONF.EQ.'A'.OR.CDCONF.EQ.'F'.OR.CDCONF.EQ.'X')) THEN
        CALL WRXFUDM(NTRJSH)
      ENDIF

!     ------------------------------------------------------------------
!*       8.    WRITE CUMULATED DIAGNOSTICS.
!              ---------------------------

      IF (LCUMFU.AND.LFBDAP.AND.
     &    (((CDCONF.EQ.'A'.OR.CDCONF.EQ.'F').AND.(NSTEP.GT.0)).OR.
     &    (CDCONF.EQ.'G'))) THEN
        CALL WRFUDM(NTRJSH)
      ENDIF

!     ------------------------------------------------------------------
!*       9.    WRITE MODEL COORDINATES.
!              -----------------------

      IF(LCOORD) THEN
        CALL ABOR1('WRMLPPADM : LCOORD NOT YET IMPLEMENTED ')
      ENDIF

!     ------------------------------------------------------------------
!*       10.    CLOSE FILES
!              ------------
      IF (MYPROC.LE.NSTROUT) THEN      ! le processeur 1 ecrit CFNHWF

        IF (LRFILAF.AND.MYPROC.EQ.1) THEN
          CALL LFILAF(IREP,NTRJSH,.FALSE.)
        ENDIF
        IF (MYPROC.EQ.1) THEN
           CALL FAIRME(IREP,NTRJSH,'KEEP')
        ELSE
           CALL FAIRME(IREP,NTRJSH,'DELETE')
        ENDIF

!*      Fichier increment
 

        IF ((NSTEP.GE.0).AND.(CDCONF.EQ.'A'.OR.CDCONF.EQ.'F'.OR.
     &          CDCONF.EQ.'P'.OR.CDCONF.EQ.'X')) THEN
          OPEN (UNIT=NULHWF,FILE=CFNHWF,FORM='FORMATTED')
          REWIND(NULHWF)
          WRITE(CLINC,'(I4.4)') IINC
          WRITE(NULHWF,'(A4)') CLINC
          CLOSE(UNIT=NULHWF,STATUS='KEEP')
        ENDIF
      ENDIF

      DEALLOCATE (ZREALBUF)
      DEALLOCATE (ZREALG)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE WRMLPPADM
