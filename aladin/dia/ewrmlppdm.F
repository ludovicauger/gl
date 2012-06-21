      SUBROUTINE EWRMLPPDM(CDCONF)

      USE YOMLUN   , ONLY : NULOUT   ,NTRJSH   ,NULHWF
      USE YOMCT0   , ONLY : LSPRT    ,LNHDYN   ,LFBDAP   ,LOUTPUT  ,
     &            LRPLANE  ,LCANARI
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDIM   , ONLY : NDGLG    ,NDLON    ,NFLEVL   ,NSEFRE   ,
     &            NFLEVG   ,NFTHER   ,NFPASS   ,NPROMA   ,NFLSUR   ,
     &            NSPEC2G  ,NSPEC2   ,NGPBLKS  ,LSPQ     ,LSPL     ,
     &            LSPI
      USE YOMGC    , ONLY : GM
      USE YOMDPHY  , ONLY : NGP      ,NGPP     ,NVOC     ,NVSO     ,
     &            NVEG     ,NVSC     ,NVSG     ,NVRS     ,NVWV     ,
     &            NVXP     ,NVXP2    ,NCOC     ,NCSS     ,NCSV     ,
     &            NCSN     ,NCWV     ,NCXP     ,NVSF     ,NVCLIP   ,
     &            NVCLIV   ,NVDIAG   ,NVCAN
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPHV     ,SPSV     ,
     &            SPOR     ,SPSP
      USE YEMSP    , ONLY : SPUB     ,SPVB
      USE YOMMP    , ONLY : MYPROC   ,MYSETW   ,MYSETV   ,NPTRLL   ,
     &            NSTROUT
      USE YOMMPG   , ONLY : NPOSSP
      USE YOMDYN   , ONLY : SITLAF   ,SIDPHI
      USE YOMOP    , ONLY : NASPIO   ,NAGDIO   ,MAXFIELD ,NBGOUT   ,
     &            NBSOUT   ,CFNHWF
      USE YOMGEM   , ONLY : NGPTOT
      USE YOMGPPB  , ONLY : GPPBUF
      USE YOMPHY   , ONLY : LSOLV
      USE YOMPHYDS , ONLY : COCEAN   ,CSOILB   ,CVEGET   ,CSNOWC   ,
     &            CSNOWG   ,CRESVR   ,CWAVES   ,CEXTRP   ,CXTRP2   ,
     &            CVARSF   ,CVCLIP   ,CVCLIV   ,CVDIAG   ,CCANRI   ,
     &            NFLDPTP
      USE YOMXFU   , ONLY : LXFU
      USE YOMCFU   , ONLY : LCUMFU
      USE YOMMCC   , ONLY : LMCC01

#ifdef DOC

!**** *EWRMLPPDM*  - writes out the model level fields to ARPEGE file(s)

!     Purpose.
!     --------
!     Write out the model level fields to ARPEGE file

!**   Interface.
!     ----------
!        *CALL* *EWRMLPPDM(CDCONF)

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
!        Original : 96-09-12 (From EWRMLPP)
!        Modified : 97-06-01 remove split files (Vijay Saravane)
!        Modified : 98-01-07 change shape of ZUVR,ZREEL (Claude Fischer)
!        Modified : 98-04-07 change dim. of ZREALBUF, ZREALG (P.LeMoigne)
!        Modified  98-04-06  R. El Khatib No packing for surface geopotential
!        Modified : 98-02-13 R. El Khatib DIWRSPE -> DIWRSPE+SPREORD
!        Modified : 98-03-31 R. El Khatib Replace ESPVDUV+ESPEREE/EREESPE by EVDUVGEO
!        Modified : 98-09-10 C. Fischer change name of passive tracers
!        Modified : 99-02-12 JF Estrade distributed I/O
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
      CHARACTER*1 CDCONF
      CHARACTER CLNPASS*19
      CHARACTER CLINC*4
      CHARACTER*16 CLPARA(MAXFIELD)
      CHARACTER*8  CLTYP(MAXFIELD)
      INTEGER      ILEV(MAXFIELD)
      CHARACTER*16 CLHER(NFTHER)
      CHARACTER*(16) CLLNOM
      REAL ZSPU(NFLSUR,NSPEC2),ZSPV(NFLSUR,NSPEC2)
      REAL ZSPECG(NSPEC2G,2+NFLEVG*(2+NFPASS+NFTHER))
      REAL ZSPEC(NSPEC2)
      REAL , ALLOCATABLE :: ZREALBUF(:,:)
      REAL , ALLOCATABLE :: ZREALG(:,:)
      REAL ZDATA(NSEFRE)
      CHARACTER, ALLOCATABLE :: CLNOMA*(16)(:)
      REAL, ALLOCATABLE :: ZVALCO(:,:)
      INTEGER, ALLOCATABLE :: ILNOMA(:)
      INTEGER, ALLOCATABLE :: ILONGD(:)
      REAL ZZVALCO(NDLON*(NDGLG+2)+2)

      INTERFACE
#include "evduvgeo.h"
      END INTERFACE

!     ------------------------------------------------------------------
!*       1.    PREPARATIONS.
!              ------------

      IMAXFL=NGPP+NVSF+NVCLIP+NVCLIV+NVDIAG
      IMAXFLSGP=IMAXFL+2+NFLEVG*(2+NFPASS+NFTHER)+3
      ALLOCATE (ZREALBUF(NGPTOT,IMAXFL))
      ALLOCATE (ZREALG(NDLON*NDGLG,IMAXFL))
      ALLOCATE (ZVALCO(NDLON*(NDGLG+2)+2,IMAXFLSGP))
      ALLOCATE (ILNOMA(IMAXFLSGP))
      ALLOCATE (ILONGD(IMAXFLSGP))
      ALLOCATE (CLNOMA(IMAXFLSGP))

      IF(LOUTPUT) WRITE(NULOUT,*) 'EWRMLPPDM NSTEP=',NSTEP

      CALL INIFAOUT(IINC,CDCONF)

      CALL SUARPIO(2)

      INUML=0
      INUMG=0
      JDIM=2+NDLON*(NDGLG+2)
      ZDATA(:)=0.
      ZREALG(:,:)=0.
      ZREALBUF(:,:)=0.

!     -----------------------------------------------------------
!*    3.   SEND SPECTRAL DATA ON MODEL LEVELS.
!          ----------------------------------

!*    3.2  SEND OUT 2 D FIELDS

      IF(LOUTPUT) WRITE(NULOUT,*) 'EWRMLPPDM : SURFACE PRESSURE'
      INUML=INUMG+1
!  Send spectral fields
      IF (NASPIO(1,INUML).NE.MYPROC) THEN
        IOPROC=NASPIO(1,INUML)
        ZSPEC(1:NSPEC2)=SPSP(1:NSPEC2)
        CALL DIWRSPE(IOPROC,INUML,0,0,NSPEC2,ZSPEC)
      ELSE
        IND=1
        DO JSP=NPOSSP(MYSETW),NPOSSP(MYSETW+1)-1
          ZSPECG(JSP,INUML)=SPSP(IND)
          IND=IND+1
        ENDDO
      ENDIF
      INUMG=INUMG+1
      CLTYP(INUMG)='SURF'
      CLPARA(INUMG)='PRESSION'
      ILEV(INUMG)=0

      IF(LOUTPUT) WRITE(NULOUT,*) 'EWRMLPPDM : OROGRAPHIE'
      INUML=INUMG+1
!  Send spectral fields
      IF (NASPIO(1,INUML).NE.MYPROC) THEN
        IOPROC=NASPIO(1,INUML)
        ZSPEC(1:NSPEC2)=SPOR(1:NSPEC2)
        CALL DIWRSPE(IOPROC,INUML,0,0,NSPEC2,ZSPEC)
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

!*    3.3  SEND OUT 3 D FIELDS

!*    3.3.1 PASSAGE AU VENT PHYSIQUE

      CALL EVDUVGEO(NFLSUR,NFLEVL,SPVOR,SPDIV,SPUB,SPVB,ZSPU,ZSPV)

      IF(LOUTPUT) WRITE(NULOUT,*) 'EWRMLPPDM : COMPOSANTE U DU VENT'
      INUML=INUMG+NPTRLL(MYSETV)-1
      DO JLEV=1,NFLEVL
        JLEVG=NPTRLL(MYSETV)+JLEV-1
        INUML=INUML+1
        DO JSE=1,NSPEC2
          ZSPEC(JSE) = ZSPU(JLEV,JSE)
        ENDDO
!  Send spectral fields
        IF (NASPIO(1,INUML).NE.MYPROC) THEN
          IOPROC=NASPIO(1,INUML)
          CALL DIWRSPE(IOPROC,INUML,0,JLEVG,NSPEC2,ZSPEC)
        ELSE
          IND=1
          DO JSP=NPOSSP(MYSETW),NPOSSP(MYSETW+1)-1
            ZSPECG(JSP,INUML)=ZSPEC(IND)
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

      IF(LOUTPUT) WRITE(NULOUT,*) 'EWRMLPPDM : COMPOSANTE V DU VENT'
      INUML=INUMG+NPTRLL(MYSETV)-1
      DO JLEV=1,NFLEVL
        JLEVG=NPTRLL(MYSETV)+JLEV-1
        INUML=INUML+1
        DO JSE=1,NSPEC2
          ZSPEC(JSE) = ZSPV(JLEV,JSE)
        ENDDO
!  Send spectral fields
        IF (NASPIO(1,INUML).NE.MYPROC) THEN
          IOPROC=NASPIO(1,INUML)
          CALL DIWRSPE(IOPROC,INUML,0,JLEVG,NSPEC2,ZSPEC)
        ELSE
          IND=1
          DO JSP=NPOSSP(MYSETW),NPOSSP(MYSETW+1)-1
            ZSPECG(JSP,INUML)=ZSPEC(IND)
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

!*    3.3.3  CODE AND SEND OUT THERMODYNAMIC VARIABLES.

      IFTHER=0
      IF (NFTHER.GE.1) THEN
        IF (.NOT.LSPRT) THEN
          IFTHER=IFTHER+1
          CLHER(IFTHER)='TEMPERATURE     '
        ENDIF
        IF (LSPQ) THEN
          IFTHER=IFTHER+1
          CLHER(IFTHER)='HUMI.SPECIFIQUE '
        ENDIF
        IF (LSPL) THEN
          IFTHER=IFTHER+1
          CLHER(IFTHER)='EAU.LIQ.SP      '
        ENDIF
        IF (LSPI) THEN
          IFTHER=IFTHER+1
          CLHER(IFTHER)='EAU.SOL.SP      '
        ENDIF
        IF (LNHDYN) THEN
          IFTHER=IFTHER+1
          CLHER(IFTHER)='PRESS.DEPARTURE '
          ISPD=IFTHER
          IFTHER=IFTHER+1
          CLHER(IFTHER)='VERTIC.DIVERGENC'
          ISVD=IFTHER
        ENDIF
        IF (IFTHER.LT.NFTHER) THEN
          DO JVAR=IFTHER+1,NFTHER
            WRITE(UNIT=CLHER(JVAR),FMT='(''THERMODY'',I4.4)') JVAR
          ENDDO
        ENDIF
      ENDIF

      DO JVAR=1,NFTHER

        IF(LOUTPUT) WRITE(NULOUT,*)
     &               'EWRMLPPDM : THERMODYNAMIC VARIABLE ',JVAR
        INUML=INUMG+NPTRLL(MYSETV)-1
        DO JLEV=1,NFLEVL
          JLEVG=NPTRLL(MYSETV)+JLEV-1
          INUML=INUML+1
          IF(LNHDYN) THEN
            IF(JVAR.EQ.ISPD) THEN
              DO JJ=1,NSPEC2
                ZSPEC(JJ)=SPHV(JLEV,JJ,JVAR)*SITLAF(JLEV)
              ENDDO
            ELSEIF(JVAR.EQ.ISVD) THEN
              DO JJ=1,NSPEC2
                ZSPEC(JJ)=SPHV(JLEV,JJ,JVAR)*SIDPHI(JLEV)
              ENDDO
            ELSE
              DO JJ=1,NSPEC2
                ZSPEC(JJ)=SPHV(JLEV,JJ,JVAR)
              ENDDO
            ENDIF
          ELSE
            DO JJ=1,NSPEC2
              ZSPEC(JJ)=SPHV(JLEV,JJ,JVAR)
            ENDDO
          ENDIF
!  Send spectral fields
          IF (NASPIO(1,INUML).NE.MYPROC) THEN
            IOPROC=NASPIO(1,INUML)
            CALL DIWRSPE(IOPROC,INUML,0,JLEVG,NSPEC2,ZSPEC)
          ELSE
            IND=1
            DO JSP=NPOSSP(MYSETW),NPOSSP(MYSETW+1)-1
              ZSPECG(JSP,INUML)=ZSPEC(IND)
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

!*    3.3.4   CODE AND SEND OUT PASSIVE SCALARS

      DO JVAR=1,NFPASS

        IF(LOUTPUT) WRITE(NULOUT,*) 'EWRMLPPDM : SCALAR  ',JVAR
        WRITE(UNIT=CLNPASS,FMT='(''#'',I3.3,''.SCALAR '')') JVAR
        INUML=INUMG+NPTRLL(MYSETV)-1
        DO JLEV=1,NFLEVL
          JLEVG=NPTRLL(MYSETV)+JLEV-1
          INUML=INUML+1
          DO JSE=1,NSPEC2
            ZSPEC(JSE)=SPSV(JLEV,JSE,JVAR)
          ENDDO
!  Send spectral fields
          IF (NASPIO(1,INUML).NE.MYPROC) THEN
            IOPROC=NASPIO(1,INUML)
            CALL DIWRSPE(IOPROC,INUML,0,JLEVG,NSPEC2,ZSPEC)
          ELSE
            IND=1
            DO JSP=NPOSSP(MYSETW),NPOSSP(MYSETW+1)-1
              ZSPECG(JSP,INUML)=ZSPEC(IND)
              IND=IND+1
            ENDDO
          ENDIF
        ENDDO

        DO JLEV=1,NFLEVG
          INUMG=INUMG+1
          CLTYP(INUMG)='S       '
          CLPARA(INUMG)=CLNPASS
          ILEV(INUMG)=JLEV
        ENDDO

      ENDDO   ! JVAR

      NBSOUT=INUMG   ! used in diwrgrid and wrdisfa

!     ------------------------------------------------------------
!*    4.0   SEND OUT GRID POINT FIELDS.
!           --------------------------

!*    4.1   COPY FROM NPROMA FORMAT TO FIELD FORMAT

      IFIELDST=NGPP+NVSF+NVCLIP+NVCLIV+NVDIAG
      IFLDSCH=IMAXFL
      ICHUNKS=(IFIELDST-1)/IFLDSCH+1

!vj
      if (ichunks.gt.1) then
        write(0,*) "ewrmlppdm : ichunks.gt.1 !"
        write(0,*) "ewrmlppdm : ifieldst,jpmaxfl ",
     &   ifieldst,ifldsch
        call flush(0)
        call abor1("ewrmlppdm : augmenter jpmaxfl !")
      endif
!vj
      IJUMP=MIN(NPROMA,NGPTOT)

      IDIMG=NDLON*NDGLG

      DO JCH=1,ICHUNKS

        IBF=(JCH-1)*IFLDSCH+1
        IEF=MIN(JCH*IFLDSCH,IFIELDST)
        INF=IEF-IBF+1
        ZREALBUF=0.

        IFIELM=0
        DO JF=IBF,IEF
          II=0
          IFIELM=IFIELM+1
          DO  IST=1,NGPTOT,IJUMP
            IEND=MIN(IST+IJUMP-1,NGPTOT)
            ISKIP=IEND-IST+1
            DO  J=IST,IEND
              IINDEX=II*IJUMP+(NFLDPTP(JF)-1)*ISKIP+J-IST+1
              ZREALBUF(J,IFIELM)=GPPBUF(IINDEX)
            ENDDO
            II=II+NGP
          ENDDO
        ENDDO

!*      4.3   SEND PROGNOSTIC FIELDS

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
                IF (NAGDIO(1,INUMG).NE.MYPROC) THEN
                  IOPROC=NAGDIO(1,INUMG)
                  CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,
     &                          ZREALBUF(1,IFIELM),.FALSE.)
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
                IF (NAGDIO(1,INUMG).NE.MYPROC) THEN
                  IOPROC=NAGDIO(1,INUMG)
                  CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,
     &                          ZREALBUF(1,IFIELM),.FALSE.)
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
                IF (NAGDIO(1,INUMG).NE.MYPROC) THEN
                  IOPROC=NAGDIO(1,INUMG)
                  CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,
     &                          ZREALBUF(1,IFIELM),.FALSE.)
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
                IF (NAGDIO(1,INUMG).NE.MYPROC) THEN
                  IOPROC=NAGDIO(1,INUMG)
                  CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,
     &                          ZREALBUF(1,IFIELM),.FALSE.)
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
              IF (NAGDIO(1,INUMG).NE.MYPROC) THEN
                IOPROC=NAGDIO(1,INUMG)
                CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,
     &                        ZREALBUF(1,IFIELM),.FALSE.)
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
              IF (NAGDIO(1,INUMG).NE.MYPROC) THEN
                IOPROC=NAGDIO(1,INUMG)
                CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,
     &                        ZREALBUF(1,IFIELM),.FALSE.)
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
            IF(IFIELD.GE.IBF.AND.IFIELD.LE.IEF) THEN
              IFIELM=IFIELD-IBF+1
              IF(CWAVES(JC,JV).NE.'                ') THEN
                INUMG=INUMG+1
                CLTYP(INUMG)=CWAVES(JC,JV)(1:4)
                CLPARA(INUMG)=CWAVES(JC,JV)(5:)
                ILEV(INUMG)=0
                JNUMG=INUMG-NBSOUT
!  Send grid point field
                IF (NAGDIO(1,INUMG).NE.MYPROC) THEN
                IOPROC=NAGDIO(1,INUMG)
                CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,
     &                        ZREALBUF(1,IFIELM),.FALSE.)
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
            IF(IFIELD.GE.IBF.AND.IFIELD.LE.IEF) THEN
              IFIELM=IFIELD-IBF+1
              IF(CEXTRP(JC,JV).NE.'                ') THEN
                INUMG=INUMG+1
                CLTYP(INUMG)=CEXTRP(JC,JV)(1:4)
                CLPARA(INUMG)=CEXTRP(JC,JV)(5:)
                ILEV(INUMG)=0
                JNUMG=INUMG-NBSOUT
!  Send grid point field
                IF (NAGDIO(1,INUMG).NE.MYPROC) THEN
                  IOPROC=NAGDIO(1,INUMG)
                  CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,
     &                          ZREALBUF(1,IFIELM),.FALSE.)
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
          IF(IFIELD.GE.IBF.AND.IFIELD.LE.IEF) THEN
            IFIELM=IFIELD-IBF+1
            IF(CXTRP2(JV).NE.'                ') THEN
              INUMG=INUMG+1
              CLTYP(INUMG)=CXTRP2(JV)(1:4)
              CLPARA(INUMG)=CXTRP2(JV)(5:)
              ILEV(INUMG)=0
              JNUMG=INUMG-NBSOUT
!  Send grid point field
              IF (NAGDIO(1,INUMG).NE.MYPROC) THEN
                IOPROC=NAGDIO(1,INUMG)
                CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,
     &                        ZREALBUF(1,IFIELM),.FALSE.)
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
          IF(IFIELD.GE.IBF.AND.IFIELD.LE.IEF) THEN
            IF(CCANRI(JC).NE.'                ') THEN
              IF(CCANRI(JC).NE.'SURFANALYSISMASK'.AND.
     &           CCANRI(JC).NE.'CLSINCR.HUMI2M  '     ) THEN
                INUMG=INUMG+1
                IFIELD=IFIELD+1
                IFIELM=IFIELD-IBF+1+IFIELM1
                CLTYP(INUMG)=CCANRI(JC)(1:4)
                CLPARA(INUMG)=CCANRI(JC)(5:)
                ILEV(INUMG)=0
                JNUMG=INUMG-NBSOUT
                IF (LRPLANE) THEN
                  IF (CCANRI(JC).EQ.'CLSVENT.ZONAL   '.OR.
     &                CCANRI(JC).EQ.'CLSVENT.MERIDIEN'    )
     &                  ZREALBUF(:,IFIELM)=ZREALBUF(:,IFIELM)*GM(:)
                ENDIF
!  Send grid point field
                IF (NAGDIO(1,INUMG).NE.MYPROC) THEN
                  IOPROC=NAGDIO(1,INUMG)
                  CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,
     &                          ZREALBUF(1,IFIELM),.FALSE.)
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

!*      4.4   SEND OUT CLIMATOLOGICAL FIELDS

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
              IF (NAGDIO(1,INUMG).NE.MYPROC) THEN
                IOPROC=NAGDIO(1,INUMG)
                CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,
     &                        ZREALBUF(1,IFIELM),.FALSE.)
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
              IF (NAGDIO(1,INUMG).NE.MYPROC) THEN
                IOPROC=NAGDIO(1,INUMG)
                CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,
     &                        ZREALBUF(1,IFIELM),.FALSE.)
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
              IF (NAGDIO(1,INUMG).NE.MYPROC) THEN
                IOPROC=NAGDIO(1,INUMG)
                CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,
     &                        ZREALBUF(1,IFIELM),.FALSE.)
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
              IF (NAGDIO(1,INUMG).NE.MYPROC) THEN
                IOPROC=NAGDIO(1,INUMG)
                CALL DIWRGRID(IOPROC,INUMG,0,NGPTOT,
     &                          ZREALBUF(1,IFIELM),.FALSE.)
              ELSE
                DO J=1,NGPTOT
                  ZREALG(J,IFIELD)=ZREALBUF(J,IFIELM)
                ENDDO
              ENDIF
            ENDIF
          ENDIF
        ENDDO

      ENDDO

      NBGOUT=JNUMG   ! used in diwrgrid and wrdisfa

      INUMTOT=NBSOUT+NBGOUT

! RECEPTION ET ECRITURE DES CHAMPS

      IF ( MYPROC.LE.NSTROUT ) THEN
        CALL FAVEUR(IREP,NTRJSH,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,
     &              IDMOPL)
        INGRIG=0
      ENDIF
      DO IFLD=1,NBSOUT
        IF (NASPIO(1,IFLD).EQ.MYPROC) THEN
!  Recv spectral field and write it
          IOPROC=NASPIO(1,IFLD)
          CALL DIWRSPE(IOPROC,IFLD,1,ILEV(IFLD),NSPEC2G,ZSPECG(1,IFLD))
          CALL SPREORD(1,ZDATA,ZSPECG(1,IFLD),.FALSE.)
          IF (CLTYP(IFLD).EQ.'SPECSURF'.AND.
     &        CLPARA(IFLD).EQ.'GEOPOTENTIEL') THEN
            CALL FAGOTE(IREP,NTRJSH,INGRIG,INBPDG,INBCSP,ISTRON,IPUILA,
     &                  IDMOPL)
          ENDIF
          CALL FACOND (IREP,NTRJSH,CLTYP(IFLD),ILEV(IFLD),CLPARA(IFLD),
     &                 ZDATA,.TRUE.,CLNOMA(IFLD),ILNOMA(IFLD),
     &                 ZVALCO(1,IFLD),ILONGD(IFLD))
          IF (MYPROC.NE.1)
     &    CALL DICOMOUT(CLNOMA(IFLD),ILNOMA(IFLD),ZVALCO(1,IFLD),
     &                  ILONGD(IFLD),ILONGD(IFLD),IFLD)
          IF (CLTYP(IFLD).EQ.'SPECSURF'.AND.
     &        CLPARA(IFLD).EQ.'GEOPOTENTIEL') THEN
            CALL FAGOTE(IREP,NTRJSH,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,
     &                  IDMOPL)
          ENDIF
          IF(LOUTPUT)
     &      WRITE(NULOUT,'(2X,A,A,I3.3,'' WRITTEN TO ARPEGE FILE '')')
     &      CLTYP(IFLD),CLPARA(IFLD),ILEV(IFLD)
        ENDIF
      ENDDO

      DO IFLD=1,NBGOUT
        JFLD=NBSOUT+IFLD
        IF (NAGDIO(1,JFLD).EQ.MYPROC) THEN
!  Recv grid point field and write it
          IOPROC=NAGDIO(1,JFLD)
          CALL DIWRGRID(IOPROC,JFLD,1,IDIMG,ZREALG(1,IFLD),.FALSE.)
          CALL FACOND (IREP,NTRJSH,CLTYP(JFLD),1,CLPARA(JFLD),
     &                 ZREALG(1,IFLD),.FALSE.,CLNOMA(JFLD),ILNOMA(JFLD),
     &                 ZVALCO(1,JFLD),ILONGD(JFLD))
          IF (MYPROC.NE.1)
     &    CALL DICOMOUT(CLNOMA(JFLD),ILNOMA(JFLD),ZVALCO(1,JFLD),
     &                  ILONGD(JFLD),ILONGD(JFLD),JFLD)
          IF(LOUTPUT)
     &      WRITE(NULOUT,'(2X,A,A,I3.3,'' WRITTEN TO ARPEGE FILE '')')
     &      CLTYP(JFLD),CLPARA(JFLD),ILEV(JFLD)
        ENDIF
      ENDDO

      IF (MYPROC.EQ.1) THEN
        DO IFL=1,NBSOUT+NBGOUT
          IF (NAGDIO(1,IFL).NE.1)
     &    CALL DICOMOUT(CLNOMA(IFL),ILNOMA(IFL),ZVALCO(1,IFL),
     &                  ILONGD(IFL),JDIM,IFL)
          CLLNOM=CLNOMA(IFL)
          ZZVALCO=0.
          ZZVALCO(1:ILONGD(IFL))=ZVALCO(1:ILONGD(IFL),IFL)
          CALL FAISAN (IREP,NTRJSH,CLLNOM(1:ILNOMA(IFL)),
     &                 ZZVALCO,ILONGD(IFL))
        ENDDO
      ENDIF

      DEALLOCATE (ZVALCO)
      DEALLOCATE (ILNOMA)
      DEALLOCATE (ILONGD)
      DEALLOCATE (CLNOMA)

!     ------------------------------------------------------------------
!*       7.    WRITE INSTANTANEOUS DIAGNOSTICS
!              -------------------------------

      IF (LXFU.AND.LFBDAP.AND.
     &    (CDCONF.EQ.'A'.OR.CDCONF.EQ.'F'.OR.CDCONF.EQ.'X')) THEN
        CALL WRXFUDM(NTRJSH)
      ENDIF

!     ------------------------------------------------------------------
!*       8.    WRITE CUMULATED DIAGNOSTICS
!              ---------------------------

      IF (LCUMFU.AND.LFBDAP.AND.
     &    (((CDCONF.EQ.'A'.OR.CDCONF.EQ.'F').AND.(NSTEP.GT.0)).OR.
     &    (CDCONF.EQ.'G'))) THEN
        CALL WRFUDM(NTRJSH)
      ENDIF

!     ------------------------------------------------------------------
!*       9.    CLOSE FILES
!              -----------
      IF (MYPROC.LE.NSTROUT) THEN      ! le processeur 1 ecrit CFNHWF

        IF (LRFILAF.AND.MYPROC.EQ.1) THEN
          CALL LFILAF(IREP,NTRJSH,.FALSE.)
        ENDIF
        IF (MYPROC.EQ.1) THEN
           CALL FAIRME(IREP,NTRJSH,'KEEP')
        ELSE
           CALL FAIRME(IREP,NTRJSH,'DELETE')
        ENDIF

!       Fichier increment

        IF ((NSTEP.GE.0).AND.(CDCONF.EQ.'A'.OR.CDCONF.EQ.'F'.OR.
     &          CDCONF.EQ.'P'.OR.CDCONF.EQ.'X')) THEN
          OPEN (UNIT=NULHWF,FILE=CFNHWF,FORM='FORMATTED')
          REWIND(NULHWF)
          WRITE(CLINC,'(I4.4)') IINC
          WRITE(NULHWF,'(A4)') CLINC
          CLOSE(UNIT=NULHWF,STATUS='KEEP')
        ENDIF

      ENDIF

      IF (ALLOCATED(ZREALBUF)) DEALLOCATE(ZREALBUF)
      IF (ALLOCATED(ZREALG)) DEALLOCATE(ZREALG)

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE EWRMLPPDM
