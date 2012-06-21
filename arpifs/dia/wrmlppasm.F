      SUBROUTINE WRMLPPASM(CDCONF)


      USE YOMLUN   , ONLY : NULOUT   ,NTRJSH   ,NULHWF
      USE YOMCT0   , ONLY : NCONF    ,LIOGPP   ,LIOGPUA  ,LCOORD   ,
     &            LRPOLE   ,LNHDYN   ,LOBSC1   ,LFBDAP   ,LRPLANE  ,
     &            LCANARI
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDLON    ,NFLEV    ,
     &            NFTHER   ,NFPASS   ,NFGPUA   ,NSEFRE   ,NSPEC2   ,
     &            NS3D     ,NS2D     ,LGPUA    ,LGPQ     ,LGPL     ,
     &            LGPI     ,LGPA     ,LSPQ     ,LSPL     ,LSPI
      USE YOMGC    , ONLY : GELAM    ,GELAT    ,GM
      USE YOMDPHY  , ONLY : NGP      ,NGPP     ,NVOC     ,NVSO     ,
     &            NVEG     ,NVSC     ,NVSG     ,NVRS     ,NVXP2    ,
     &            NCOC     ,NCSS     ,NCSV     ,NCSN     ,NVSF     ,
     &            NVCLIP   ,NVCLIV   ,NVDIAG   ,NVCAN
      USE YOMLAP   , ONLY : NVALUE   ,NSPINDX  ,RLAPDI   ,RLAPIN
      USE YOMVV1   , ONLY : VVP00
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPHV     ,SPSPD    ,
     &            SPSVD    ,SPSV     ,SPSP     ,SP5SP    ,SPOR
      USE YOMDYN   , ONLY : SIDELP   ,SITLAF   ,SIDPHI   ,NLOSP    ,
     &            TSTEP
      USE YOMPHY   , ONLY : LMPHYS   ,LSOLV
      USE YOEPHY   , ONLY : LEPHYS
      USE YOMOP    , ONLY : CFNSH    ,CNMCA    ,CFNRF    ,CFNAN    ,
     &            CFNGR    ,CFNHWF   ,CFNDEP   ,LINC     ,NLPATH
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NBDYSZ
      USE YOMVAR   , ONLY : NSIM4D   ,LTRREF   ,LMADIA   ,LTWANA   ,
     &            LTWGRA   ,LTWLCZ
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMIOS   , ONLY : NIOGPUA  ,NPCKFGU  ,NEXPBGU  ,NIOGPP   ,
     &            NBLIOGP  ,NIOBFGP  ,NPCKFGP  ,NEXPBGP
      USE YOMPHYDS , ONLY : COCEAN   ,CSOILB   ,CVEGET   ,CSNOWC   ,
     &            CSNOWG   ,CRESVR   ,CVARSF   ,CVCLIP   ,CVCLIV   ,
     &            CVDIAG   ,CCANRI   ,NFLDPTP
      USE YOMCST   , ONLY : RDAY
      USE YOMPPC   , ONLY : LRMLP    ,LRSUP
      USE YOMXFU   , ONLY : LXFU
      USE YOMCFU   , ONLY : LCUMFU
      USE YOMMCC   , ONLY : LMCC01
      USE YOMGPUAB , ONLY : NLENGUB  ,GPUABUF  ,NSTAGUB
      USE YOMSENS  , ONLY : LGRVOL

#ifdef DOC

!**** *WRMLPP*  - writes out the model level fields to ARPEGE file(s)

!     Purpose.
!     --------
!     Write out the model level fields to ARPEGE file

!**   Interface.
!     ----------
!        *CALL* *WRMLPPASM(CDCONF)

!        Explicit arguments :     CDCONF - configuration of call
!        --------------------

!        Implicit arguments :      The state variables of the model
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!         FAITOU
!         FANDAR    (see manipulation de Fichier ARPEGE)
!         FAIENC
!         FAIRME

!     Reference.
!     ----------
!        Note de travail ARPEGE NR 17


!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!       Original : 93-10-20 (From WRMLPP, separete ARPEGE output)
!       Modified  93-12-08  E.BAZILE     (Liquid Water and Ice Spectral)
!       Modified  94-11-02  M.Hamrud   (Remove "modern" p.p. ref.)
!       Modified by EB and DG : 94-10-07 implementation of ISBA
!       Modified  95-01-12  E.BAZILE     (Liquid Water and Ice Grid Point)
!       Modified  95-04-10  F. Bouttier  gradient processing
!       Modified  95-06-06  L. Isaksen (Reordering of spectral arrays)
!       Modified  95-12-22  M.Hamrud    Change of ZGDSP layout
!       Modified  95-10-20  M.Hamrud (Interface block for EXTGPF)
!       Modified  96-01-08  M.F. MPP group Distribu. env.
!       Modified  97-08     T. Bergot : clean gradient processing
!       Modified  98-02     T. Bergot : SV processing
!       Modified  98-04-06  R. El Khatib No packing for surface geopotential
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

#include "fcttim.h"

      PARAMETER(JPMAXFL=14)
      CHARACTER*1 CDCONF
      CHARACTER CLFNSH*210,CLFNRF*16,CLFANA*16,CLHER(NFTHER)*16,CLR1*5
      CHARACTER CLFNGG*16,CLR2*4,CLHERGP(NFGPUA)*16
      CHARACTER CLASS*16
      CHARACTER CLFGRA*16
       CHARACTER CLFSV*16
      CHARACTER CLFDEP*20
      CHARACTER CLINC*4
      REAL ZGELA(NDLON*(NDGL+2))
      REAL ZFPDAT(NSEFRE),ZREAL(NDLON*(NDGL+2),JPMAXFL)
      REAL ZSPTMP(NSPEC2)
      REAL ZGDSP(NBDYSZ),ZGDSP5(NBDYSZ)
      INTEGER IGRIB(NSPEC2),IDATEF(11),IGRIG(NDLON*NDGL)
      INTEGER IFLDPTU(NFGPUA),ILEVEL(NFGPUA)
      INTEGER ILMO(12)

      INTERFACE
#include "extgpf.h"
      END INTERFACE            

!     ------------------------------------------------------------------
!*       1.    PREPARATIONS.
!              ------------

!*       1.1   OPEN FILES: REFERENCE TRAJECTORY OR CURRENT TRAJECTORY

      IREP=0
      IINC=0
      LLPOLE = LRPOLE .AND. NDGSA.LE.0

      IF (LTRREF) THEN

        CLR1 = CFNRF(1:5)
        CLR2 = CFNRF(6:9)
        IF (NSTEP.LT.0) THEN
          WRITE(CLFNRF,'(A5,A4,I5.4)') CLR1,CLR2,NSTEP
        ELSE
          IF (LINC) THEN
            IINC=NINT(REAL(NSTEP)*TSTEP/3600.)
          ELSE
            IINC=NSTEP
          ENDIF
          WRITE(CLFNRF,'(A5,A4,''+'',I4.4)') CLR1,CLR2,IINC
        ENDIF
        WRITE(NULOUT,'('' WRITE TRAJECTORY ON FILE '',A16)') CLFNRF
        INBARP = NFLEV * NS3D + NS2D
        INIMES = 0
        INBARI = 0
        CALL FAITOU(IREP,NTRJSH,.TRUE.,CLFNRF,'UNKNOWN',
     &              .TRUE.,.TRUE.,INIMES,INBARP,INBARI,CNMCA)

      ELSEIF(LTWANA) THEN

        CLFANA=CFNAN
        IF (NSTEP.LT.0) THEN
          CLFANA(10:10)='-'
          IINC=ABS(NSTEP)
        ELSEIF (NCONF/100.EQ.1.OR.LOBSC1) THEN
          IMTS=NINT(REAL(NSTEP)*TSTEP/60.)
          IINC=(IMTS/60)*100+MOD(IMTS,60)
        ELSE
          IINC=NSTEP
        ENDIF
        WRITE(CLFANA(7:9),'(I3.3)') NSIM4D
        WRITE(CLFANA(11:14),'(I4.4)') IINC
        WRITE(NULOUT,'('' WRITE ANALYSIS ON FILE '',A16)') CLFANA
        INBARP = NFLEV * NS3D + NS2D
        INIMES = 0
        INBARI = 0
        CALL FAITOU(IREP,NTRJSH,.TRUE.,CLFANA,'UNKNOWN',
     &              .TRUE.,.TRUE.,INIMES,INBARP,INBARI,CNMCA)

      ELSEIF(LTWGRA) THEN

        CLFGRA=CFNGR
        IF (NSTEP.LT.0) THEN
          CLFGRA(10:10)='-'
          IINC=ABS(NSTEP)
        ELSEIF (NCONF/100.EQ.1 .OR. NCONF/100.EQ.8) THEN
          IMTS=NINT(REAL(NSTEP)*TSTEP/60.)
          IINC=(IMTS/60)*100+MOD(IMTS,60)
          IINC=NINT(real(IINC)/100.)
        ELSE
          IINC=NSTEP
        ENDIF
        WRITE(CLFGRA(7:9),'(I3.3)') NSIM4D
        WRITE(CLFGRA(11:14),'(I4.4)') IINC
        WRITE(NULOUT,'('' WRITE GRADIENT ON FILE '',A16)') CLFGRA
        INBARP = NFLEV * NS3D + NS2D
        INIMES = 0
        INBARI = 0
        CALL FAITOU(IREP,NTRJSH,.TRUE.,CLFGRA,'UNKNOWN',
     &              .TRUE.,.TRUE.,INIMES,INBARP,INBARI,CNMCA)

      ELSEIF(LMADIA) THEN

        CLFDEP=CFNDEP
        IF (NSTEP.LT.0) THEN
          CLFDEP(10:10)='-'
          IINC=ABS(NSTEP)
        ELSEIF (NCONF/100.EQ.1) THEN
          IMTS=NINT(REAL(NSTEP)*TSTEP/60.)
          IINC=(IMTS/60)*100+MOD(IMTS,60)
        ELSE
          IINC=NSTEP
        ENDIF
        WRITE(CLFDEP(7:9),'(I3.3)') NSIM4D
        WRITE(CLFDEP(11:14),'(I4.4)') IINC
        WRITE(NULOUT,'('' WRITE MOD-AN DEP. ON FILE '',A16)') CLFDEP
        INBARP = NFLEV * NS3D + NS2D
        INIMES = 0
        INBARI = 0
        CALL FAITOU(IREP,NTRJSH,.TRUE.,CLFDEP,'UNKNOWN',
     &              .TRUE.,.TRUE.,INIMES,INBARP,INBARI,CNMCA)

      ELSEIF (LTWLCZ) THEN
        CLFSV="SVARPE000+0000"
        IF (NSTEP.LT.0) THEN
          CLFSV(10:10)='-'
          IINC=ABS(NSTEP)
        ELSEIF (NCONF/100.EQ.6) THEN
          IMTS=NINT(REAL(NSTEP)*TSTEP/60.)
          IINC=(IMTS/60)*100+MOD(IMTS,60)
        ELSE
          IINC=NSTEP
        ENDIF
        WRITE(CLFSV(7:9),'(I3.3)') NSIM4D
        WRITE(CLFSV(11:14),'(I4.4)') IINC
        WRITE(NULOUT,'('' WRITE SV '',I2, '' ON FILE '',A16)')
     &   NSIM4D,CLFSV
        INBARP = NFLEV * NS3D + NS2D
        INIMES = 0
        INBARI = 0
        CALL FAITOU(IREP,NTRJSH,.TRUE.,CLFSV,'UNKNOWN',
     &   .TRUE.,.TRUE.,INIMES,INBARP,INBARI,CNMCA)

      ELSE

        CLFNSH(1:NLPATH+4)=CFNSH(1:NLPATH+4)
        IF (NSTEP.LT.0) THEN
          WRITE(CLFNSH(NLPATH+5:),'(I5.4)') NSTEP
        ELSE
          IF (LINC) THEN
            IF (CDCONF.EQ.'P'.OR.CDCONF.EQ.'X') THEN
              IINC=NINT(REAL(NSTEP-1)*TSTEP/3600.)
            ELSE
              IINC=NINT(REAL(NSTEP)*TSTEP/3600.)
            ENDIF
          ELSE
            IF (CDCONF.EQ.'P'.OR.CDCONF.EQ.'X') THEN
              IINC=NSTEP-1
            ELSE
              IINC=NSTEP
            ENDIF
          ENDIF
          WRITE(CLFNSH(NLPATH+5:),'(''+'',I4.4)') IINC
        ENDIF
        INBARP = NFLEV * NS3D + NS2D
        INIMES = 0
        INBARI = 0
        CALL FAITOU(IREP,NTRJSH,.TRUE.,CLFNSH,'UNKNOWN',
     &              .TRUE.,.TRUE., INIMES,INBARP,INBARI,CNMCA)

      ENDIF

      CALL LFIMST(IREP,NTRJSH,.FALSE.)

!*       1.2   DECIDE ON SUITABLE TIME UNIT.

      IMNUM=2**16-1
      ISEC=NINT(REAL(NSTEP)*TSTEP)
      IBUFNO=2
!    YEAR
      IDATEF(1) = NINDAT / 10000
!    MONTH
      IDATEF(2) = (NINDAT - 10000*IDATEF(1) ) / 100
!    DAY IN THE MONTH
      IDATEF(3) = NINDAT - 10000*IDATEF(1) - 100*IDATEF(2)
!    HOUR IN THE DAY   (0 OR 12)
      IDATEF(4) = NSSSSS / 3600
!    MINUTE IN THE HOUR  (0)
      IDATEF(5) = 0

      ISEC=ISEC/3600
      IF (ISEC.LE.0) THEN
!  ANALYSE INITIALISEE
        IDATEF(6) = 1
        IDATEF(7) = 0
        IDATEF(8) = 0
        IDATEF(9) = 1
      ELSE
! PREVISION A N HEURES D ECHEANCE (OU A N JOURS)
        IF (ISEC.LT.65000) THEN
          IDATEF(6) = 1
          IDATEF(7) = ISEC
        ELSE
          IDATEF(6) = 2
          IDATEF(7) = ISEC/24
        ENDIF
        IDATEF(8) = 0
        IDATEF(9) = 10
      ENDIF
      IF (NCONF.EQ.701) THEN
!  ANALYSE NON INITIALISEE
        IDATEF(7) = 0
        IDATEF(8) = 0
        IDATEF(9) = 0
      ENDIF
      IDATEF(10) = 0
      IDATEF(11) = 0
      CALL FANDAR(IREP,NTRJSH,IDATEF)

!  IDENTIFICATEUR DES FICHIERS D EBAUCHES
      CALL FAUTIF(IREP,NTRJSH,'ARP')

!      -----------------------------------------------------------
!*       2.    WRITE SPECTRAL DATA ON MODEL LEVELS.
!              -----------------------------------

      IF(LRMLP.AND.
     &   (CDCONF.EQ.'A').OR.(CDCONF.EQ.'F').OR.
     &   (CDCONF.EQ.'D').OR.(CDCONF.EQ.'J')) THEN

!*       2.2   CODE AND WRITE OUT VORTICITY.

        DO JLEV=1,NFLEV
          IF(.NOT.LTWGRA)THEN
            DO JNM=1,NSPEC2
              ZSPTMP(JNM)=SPVOR(JLEV,JNM)*RLAPIN(NVALUE(JNM))
            ENDDO
          ELSE
!         Write gradient w.r.t input variables
            ZWGHT=1.
            IF(LGRVOL) ZWGHT=1./SIDELP(JLEV)
            DO JNM=1,NSPEC2
              ZSPTMP(JNM)=SPVOR(JLEV,JNM)*RLAPDI(NVALUE(JNM))*ZWGHT
            ENDDO
          ENDIF
          DO JSP=1,NSEFRE
            ZFPDAT(JSP)=ZSPTMP(NSPINDX(JSP))
          ENDDO

          CALL FAIENC(IREP,NTRJSH,'S',JLEV,'FONC.COURANT',
     &                ZFPDAT,.TRUE.)
        ENDDO

!*       2.3   CODE AND WRITE OUT DIVERGENCE.

        DO JLEV=1,NFLEV
          IF(.NOT.LTWGRA)THEN
            DO JNM=1,NSPEC2
              ZSPTMP(JNM)=SPDIV(JLEV,JNM)*RLAPIN(NVALUE(JNM))
            ENDDO
          ELSE
!         Write gradient w.r.t input variables
            ZWGHT=1.
            IF(LGRVOL) ZWGHT=1./SIDELP(JLEV)
            DO JNM=1,NSPEC2
              ZSPTMP(JNM)=SPDIV(JLEV,JNM)*RLAPDI(NVALUE(JNM))*ZWGHT
            ENDDO
          ENDIF
          DO JSP=1,NSEFRE
            ZFPDAT(JSP)=ZSPTMP(NSPINDX(JSP))
          ENDDO

          CALL FAIENC(IREP,NTRJSH,'S',JLEV,'POT.VITESSE',
     &                ZFPDAT,.TRUE.)
        ENDDO

!*    2.4   CODE AND WRITE OUT THERMODYNAMIC VARIABLES.

        IFTHER=0
        IF(LNHDYN) THEN
          DO JLEV=1,NFLEV
            IF(.NOT.LTWGRA)THEN
              DO JJ=1,NSPEC2
                SPSPD(JLEV,JJ)=SPSPD(JLEV,JJ)*SITLAF(JLEV)
                SPSVD(JLEV,JJ)=SPSVD(JLEV,JJ)*SIDPHI(JLEV)
              ENDDO
            ELSE
!           Write radient w.r.t input variables
              ZWGHT=1.
              IF(LGRVOL) ZWGHT=1./SIDELP(JLEV)
              DO JJ=1,NSPEC2
                SPSPD(JLEV,JJ)=SPSPD(JLEV,JJ)/SITLAF(JLEV)*ZWGHT
                SPSVD(JLEV,JJ)=SPSVD(JLEV,JJ)/SIDPHI(JLEV)*ZWGHT
              ENDDO
            ENDIF
          ENDDO
        ENDIF
        IF (NFTHER.GE.1) THEN
          IFTHER=IFTHER+1
          CLHER(IFTHER)='TEMPERATURE     '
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
            IFTHER=IFTHER+1
            CLHER(IFTHER)='VERTIC.DIVERGENC'
          ENDIF
          IF (IFTHER.LT.NFTHER) THEN
            DO JVAR=IFTHER+1,NFTHER
              WRITE(UNIT=CLHER(JVAR),FMT='(''THERMODY'',I4.4)') JVAR
            ENDDO
          ENDIF
        ENDIF

        DO JVAR=1,NFTHER
          DO JLEV=1,NFLEV
            ZWGHT=1.
            IF(LTWGRA.AND.LGRVOL) ZWGHT=1./SIDELP(JLEV)
            DO JSP=1,NSEFRE
              ZFPDAT(JSP)=SPHV(JLEV,NSPINDX(JSP),JVAR)*ZWGHT
            ENDDO
            CALL FAIENC(IREP,NTRJSH,'S',JLEV,CLHER(JVAR),
     &                  ZFPDAT,.TRUE.)
          ENDDO
        ENDDO

!*       2.5   CODE AND WRITE OUT SURFACE PRESSURE.

        IF((.NOT.LTWGRA).OR.(NLOSP.EQ.1))THEN
          DO JJ=1,NSEFRE
            ZFPDAT(JJ)=SPSP(NSPINDX(JJ))
          ENDDO
        ELSE
!       Write gradient w.r.t. surface pressure
!       dJ/dps=dJ/(ps.dLogps)
          WRITE(NULOUT,*) ' CONVERTING GRAD/LOGSP INTO GRAD/SP'
          CALL SPEREESM(1,1,SPSP,ZGDSP,.FALSE.)
          IF(NCONF/100.NE.1)THEN
            CALL SPEREESM(1,1,SP5SP,ZGDSP5,.FALSE.)
          ELSE
!       In variational, SP5SP is corrupted by COSJC and COSJG
!       Use approximate Ps=1015hPa
            DO JGL=1,NDGL
              DO JLON=1,NLOEN(JGL)
                ZGDSP5(JLON+NSTAGP(JGL))=LOG(VVP00)
              ENDDO
            ENDDO
          ENDIF
          DO JGL=1,NDGL
            DO JLON=1,NLOEN(JGL)
              ZGDSP(JLON+NSTAGP(JGL))=ZGDSP(JLON+NSTAGP(JGL))/
     &                                EXP(ZGDSP5(JLON+NSTAGP(JGL)))
            ENDDO
          ENDDO
          CALL REESPESM(1,1,ZFPDAT,ZGDSP)
        ENDIF
        CALL FAIENC(IREP,NTRJSH,'SURF',1,'PRESSION',ZFPDAT,.TRUE.)

!*       2.6   CODE AND WRITE OUT OROGRAPHIE.

        DO JSP=1,NSEFRE
          ZFPDAT(JSP)=SPOR(NSPINDX(JSP))
        ENDDO

        CALL FAVEUR(IREP,NTRJSH,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,
     &   IDMOPL)
        INGRIG=0
        CALL FAGOTE(IREP,NTRJSH,INGRIG,INBPDG,INBCSP,ISTRON,IPUILA,
     &   IDMOPL)
        CALL FAIENC(IREP,NTRJSH,'SPECSURF',1,'GEOPOTENTIEL',ZFPDAT,
     &   .TRUE.)
        CALL FAGOTE (IREP,NTRJSH,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,
     &   IDMOPL)

!*       2.7   CODE AND WRITE OUT SCALAR VARIABLES.

        DO JVAR=1,NFPASS
          WRITE(UNIT=CLASS,FMT='(''SCALAIRE.'',I3.3)') JVAR
          DO JLEV=1,NFLEV
            ZWGHT=1.
            IF(LTWGRA.AND.LGRVOL) ZWGHT=1./SIDELP(JLEV)
            DO JSP=1,NSEFRE
              ZFPDAT(JSP)=SPSV(JLEV,NSPINDX(JSP),JVAR)
            ENDDO

            CALL FAIENC(IREP,NTRJSH,'S',JLEV,CLASS,ZFPDAT,.TRUE.)
          ENDDO
        ENDDO
      ENDIF

!      -----------------------------------------------------------
!*       4.0   WRITE OUT GRID POINT FIELDS.
!              ---------------------------

      IF (LRSUP.AND.(LMPHYS.OR.LEPHYS).AND.
     &    (CDCONF.EQ.'A'.OR.CDCONF.EQ.'F'.OR.
     &     CDCONF.EQ.'P'.OR.CDCONF.EQ.'X')
     &    .OR.LOBSC1
     &    .OR.NCONF.EQ.151
     &    .OR.NCONF.EQ.131.OR.NCONF.EQ.101) THEN

!*       4.1   COPY FROM NPROMA FORMAT TO FIELD FORMAT

        IFPT=NLOEN(1)+1
        IPTS=0
        DO JGL=1,NDGL
          IPTS=IPTS+NLOEN(JGL)
        ENDDO
        ILPT=IFPT+IPTS-1

        IFIELDST=NGPP+NVSF+NVCLIP+NVCLIV+NVDIAG
        IFLDSCH=JPMAXFL
        ICHUNKS=(IFIELDST-1)/IFLDSCH+1

        DO JCH=1,ICHUNKS
          IBF=(JCH-1)*IFLDSCH+1
          IEF=MIN(JCH*IFLDSCH,IFIELDST)
          INF=IEF-IBF+1
          CALL EXTGPF(INF,NGP,NIOGPP,NIOBFGP,NBLIOGP,LIOGPP,
     &                GPPBUF,NLENGPPB,NSTAGPPB,NFLDPTP,IBF,
     &                NPCKFGP,NEXPBGP,ZREAL)

!*       4.3   WRITE PROGNOSTIC FIELDS

          IFIELD=0
          DO JC=1,NCOC
            DO JV=1,NVOC
              IFIELD=IFIELD+1
              IF(IFIELD.GE.IBF.AND.IFIELD.LE.IEF) THEN
                IFIELM=IFIELD-IBF+1
                IF(COCEAN(JC,JV).NE.'                ') THEN
                  CALL FAIENC(IREP,NTRJSH,COCEAN(JC,JV)(1:4),1,
     &                        COCEAN(JC,JV)(5:),ZREAL(1,IFIELM),.FALSE.)
                  WRITE(NULOUT,'(2X,A,'' WRITTEN TO ARPEGE FILE'',
     &                    '' FROM OCEAN '',I2.2,1X,I2.2,1X,I3.3)')
     &                 COCEAN(JC,JV),JC,JV,NFLDPTP(IFIELD)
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
                  CALL FAIENC(IREP,NTRJSH,CSOILB(JC,JV)(1:4),1,
     &                        CSOILB(JC,JV)(5:),ZREAL(1,IFIELM),.FALSE.)
                  WRITE(NULOUT,'(2X,A,'' WRITTEN TO ARPEGE FILE'',
     &                    '' FROM SOILB '',I2.2,1X,I2.2,1X,I3.3)')
     &                 CSOILB(JC,JV),JC,JV,NFLDPTP(IFIELD)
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
                  CALL FAIENC(IREP,NTRJSH,CVEGET(JC,JV)(1:4),1,
     &                        CVEGET(JC,JV)(5:),ZREAL(1,IFIELM),.FALSE.)
                  WRITE(NULOUT,'(2X,A,'' WRITTEN TO ARPEGE FILE'',
     &                    '' FROM VEGET '',I2.2,1X,I2.2,1X,I3.3)')
     &                 CVEGET(JC,JV),JC,JV,NFLDPTP(IFIELD)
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
                  CALL FAIENC(IREP,NTRJSH,CSNOWC(JC,JV)(1:4),1,
     &                        CSNOWC(JC,JV)(5:),ZREAL(1,IFIELM),.FALSE.)
                  WRITE(NULOUT,'(2X,A,'' WRITTEN TO ARPEGE FILE'',
     &                    '' FROM SNOWC '',I2.2,1X,I2.2,1X,I3.3)')
     &                 CSNOWC(JC,JV),JC,JV,NFLDPTP(IFIELD)
                ENDIF
              ENDIF
            ENDDO
          ENDDO

          DO JV=1,NVSG
            IFIELD=IFIELD+1
            IF(IFIELD.GE.IBF.AND.IFIELD.LE.IEF) THEN
              IFIELM=IFIELD-IBF+1
              IF(CSNOWG(JV).NE.'                ') THEN
                CALL FAIENC(IREP,NTRJSH,CSNOWG(JV)(1:4),1,
     &                      CSNOWG(JV)(5:),ZREAL(1,IFIELM),.FALSE.)
                WRITE(NULOUT,'(2X,A,'' WRITTEN TO ARPEGE FILE'',
     &                  '' FROM SNOWG '',I2.2,1X,I2.2,1X,I3.3)')
     &               CSNOWG(JV),JV,NFLDPTP(IFIELD)
              ENDIF
            ENDIF
          ENDDO

          DO JV=1,NVRS
            IFIELD=IFIELD+1
            IF(IFIELD.GE.IBF.AND.IFIELD.LE.IEF) THEN
              IFIELM=IFIELD-IBF+1
              IF(CRESVR(JV).NE.'                ') THEN
                CALL FAIENC(IREP,NTRJSH,CRESVR(JV)(1:4),1,
     &                      CRESVR(JV)(5:),ZREAL(1,IFIELM),.FALSE.)
                WRITE(NULOUT,'(2X,A,'' WRITTEN TO ARPEGE FILE'',
     &                  '' FROM RESVR '',I2.2,1X,I2.2,1X,I3.3)')
     &               CRESVR(JV),JV,NFLDPTP(IFIELD)
              ENDIF
            ENDIF
          ENDDO
          IFIELD=IFIELD+NVXP2

          IF (LCANARI.AND.LSOLV) THEN
            IFISBA=5
          ELSE
            IFISBA=0
          ENDIF
          IFCAN=NVCAN-IFISBA
          DO JC=1,IFCAN
            IFIELD=IFIELD+1
            IF(IFIELD.GE.IBF.AND.IFIELD.LE.IEF) THEN
              IFIELM=IFIELD-IBF+1
              IF(CCANRI(JC).NE.'                '.AND.
     &           CCANRI(JC).NE.'SURFANALYSISMASK'.AND.
     &           CCANRI(JC).NE.'CLSINCR.HUMI2M  '     ) THEN
                IF (LRPLANE) THEN
                  IF (CCANRI(JC).EQ.'CLSVENT.ZONAL   '.OR.
     &                CCANRI(JC).EQ.'CLSVENT.MERIDIEN'    ) THEN
                    IND=NLOEN(1)
                    DO JGL = 1 , NDGL
                      DO JLON = 1 , NLOEN(JGL)
                        ZREAL(IND+JLON,IFIELM)=
     &                      ZREAL(IND+JLON,IFIELM)*GM(JLON+NSTAGP(JGL))
                      ENDDO
                      IND=IND+NLOEN(JGL)
                    ENDDO
                  ENDIF
                ENDIF
                CALL FAIENC(IREP,NTRJSH,CCANRI(JC)(1:4),0,
     &                      CCANRI(JC)(5:),ZREAL(1,IFIELM),.FALSE.)
                WRITE(NULOUT,'(2X,A,'' WRITTEN TO ARPEGE FILE'',
     &                  '' FROM CANRI '',I2.2,1X,I2.2,1X,I3.3)')
     &               CCANRI(JC),JC,NFLDPTP(IFIELD)
              ENDIF
            ENDIF
          ENDDO
          IFIELD=IFIELD+IFISBA

!*       4.4   WRITE CLIMATOLOGICAL FIELDS

          DO JV=1,NVSF
            IFIELD=IFIELD+1
            IF(IFIELD.GE.IBF.AND.IFIELD.LE.IEF) THEN
              IFIELM=IFIELD-IBF+1
              IF(CVARSF(JV).NE.'                '.AND..NOT.LMCC01)THEN
                CALL FAIENC(IREP,NTRJSH,CVARSF(JV)(1:4),1,
     &                      CVARSF(JV)(5:),ZREAL(1,IFIELM),.FALSE.)
                WRITE(NULOUT,'(2X,A,'' WRITTEN TO ARPEGE FILE'',
     &                  '' FROM VARSF '',I2.2,1X,I2.2,1X,I3.3)')
     &               CVARSF(JV),JV,NFLDPTP(IFIELD)
              ENDIF
            ENDIF
          ENDDO

          DO JV=1,NVCLIP
            IFIELD=IFIELD+1
            IF(IFIELD.GE.IBF.AND.IFIELD.LE.IEF) THEN
              IFIELM=IFIELD-IBF+1
              IF(CVCLIP(JV).NE.'                '.AND..NOT.LMCC01)THEN
                CALL FAIENC(IREP,NTRJSH,CVCLIP(JV)(1:4),1,
     &                      CVCLIP(JV)(5:),ZREAL(1,IFIELM),.FALSE.)
                WRITE(NULOUT,'(2X,A,'' WRITTEN TO ARPEGE FILE'',
     &                  '' FROM VCLIP '',I2.2,1X,I2.2,1X,I3.3)')
     &               CVCLIP(JV),JV,NFLDPTP(IFIELD)
              ENDIF
            ENDIF
          ENDDO

          DO JV=1,NVCLIV
            IFIELD=IFIELD+1
            IF(IFIELD.GE.IBF.AND.IFIELD.LE.IEF) THEN
              IFIELM=IFIELD-IBF+1
              IF(CVCLIV(JV).NE.'                '.AND..NOT.LMCC01)THEN
                CALL FAIENC(IREP,NTRJSH,CVCLIV(JV)(1:4),1,
     &                      CVCLIV(JV)(5:),ZREAL(1,IFIELM),.FALSE.)
                WRITE(NULOUT,'(2X,A,'' WRITTEN TO ARPEGE FILE'',
     &                  '' FROM VCLIV '',I2.2,1X,I2.2,1X,I3.3)')
     &               CVCLIV(JV),JV,NFLDPTP(IFIELD)
              ENDIF
            ENDIF
          ENDDO

          DO JV=1,NVDIAG
            IFIELD=IFIELD+1
            IF(IFIELD.GE.IBF.AND.IFIELD.LE.IEF) THEN
              IFIELM=IFIELD-IBF+1
              IF(CVDIAG(JV).NE.'                ') THEN
                CALL FAIENC(IREP,NTRJSH,CVDIAG(JV)(1:4),1,
     &                      CVDIAG(JV)(5:),ZREAL(1,IFIELM),.FALSE.)
                WRITE(NULOUT,'(2X,A,'' WRITTEN TO ARPEGE FILE'',
     &                  '' FROM VDIAG '',I2.2,1X,I2.2,1X,I3.3)')
     &               CVDIAG(JV),JV,NFLDPTP(IFIELD)
              ENDIF
            ENDIF
          ENDDO

        ENDDO
      ELSE
        WRITE(UNIT=NULOUT,FMT='(A)')
     &        ' WARNING !!!!!! SURFACE FIELDS NOT WRITTEN '
      ENDIF

!      -----------------------------------------------------------
!*       5.0   WRITE OUT UPPER AIR GRID POINT FIELDS.
!              -------------------------------------

      IF (LGPUA) THEN

!*       5.1   COPY FROM NPROMA FORMAT TO FIELD FORMAT

        IFPT = NLOEN(1)+1
        IPTS = 0
        DO JGL=1,NDGL
          IPTS = IPTS+NLOEN(JGL)
        ENDDO
        ILPT = IFPT+IPTS-1

        IPT = 0
        ICOUNT = 0
        IF (LGPQ) THEN
          IPT  = IPT+NFLEV
          DO JLEV=1,NFLEV
            ICOUNT = ICOUNT+1
            IFLDPTU(ICOUNT) = ICOUNT
            ILEVEL (ICOUNT) = JLEV
            CLHERGP(ICOUNT) = 'HUMI.SPEC.GP    '
          ENDDO
        ENDIF
        IF (LGPL) THEN
          IPT  = IPT+NFLEV
          DO JLEV=1,NFLEV
            ICOUNT = ICOUNT+1
            IFLDPTU(ICOUNT) = ICOUNT
            ILEVEL (ICOUNT) = JLEV
            CLHERGP(ICOUNT) = 'EAU.LIQ.GP      '
          ENDDO
        ENDIF
        IF (LGPI) THEN
          IPT  = IPT+NFLEV
          DO JLEV=1,NFLEV
            ICOUNT = ICOUNT+1
            IFLDPTU(ICOUNT) = ICOUNT
            ILEVEL (ICOUNT) = JLEV
            CLHERGP(ICOUNT) = 'EAU.SOL.GP      '
          ENDDO
        ENDIF
        IF (LGPA) THEN
          IPT  = IPT+NFLEV
          DO JLEV=1,NFLEV
            ICOUNT = ICOUNT+1
            IFLDPTU(ICOUNT) = ICOUNT
            ILEVEL (ICOUNT) = JLEV
            CLHERGP(ICOUNT) = 'CLOUD.COV.GP    '
          ENDDO
        ENDIF

        IFIELDST = ICOUNT
        IFLDSCH  = JPMAXFL
        ICHUNKS  = (IFIELDST-1)/IFLDSCH+1

        DO JCH=1,ICHUNKS
          IBF = (JCH-1)*IFLDSCH+1
          IEF = MIN(JCH*IFLDSCH,IFIELDST)
          INF = IEF-IBF+1
          CALL EXTGPF(INF,NFGPUA,NIOGPUA,1,1,LIOGPUA,
     &                GPUABUF,NLENGUB,NSTAGUB,IFLDPTU,IBF,
     &                NPCKFGU,NEXPBGU,ZREAL)

!*       5.3   WRITE FIELDS

          DO JF=1,INF
            JV = IBF+JF-1
            ILEV = ILEVEL(JV)
            CALL FAIENC(IREP,NTRJSH,'S',ILEV,CLHERGP(JV),ZREAL(1,JF),
     &                  .FALSE.)
          ENDDO

        ENDDO

      ENDIF

!     ------------------------------------------------------------------
!*       7.    WRITE INSTANTANEOUS DIAGNOSTICS.
!              -------------------------------

      IF (LXFU.AND.LFBDAP.AND.
     &    (CDCONF.EQ.'A'.OR.CDCONF.EQ.'F'.OR.CDCONF.EQ.'X')) THEN
        CALL WRXFUSM(NTRJSH)
      ENDIF

!     ------------------------------------------------------------------
!*       8.    WRITE CUMULATED DIAGNOSTICS.
!              ---------------------------

      IF (LCUMFU.AND.LFBDAP.AND.
     &    (((CDCONF.EQ.'A'.OR.CDCONF.EQ.'F').AND.(NSTEP.GT.0)).OR.
     &      (CDCONF.EQ.'G'))) THEN
        CALL WRFUSM(NTRJSH)
      ENDIF

!     ------------------------------------------------------------------
!*       9.    WRITE MODEL COORDINATES.
!              -----------------------

      IF(LCOORD) THEN
        IF ( LLPOLE ) THEN
          WRITE (NULOUT,*) ' POLES ARE WRITTEN '
          IDEB = 0
          IFIN = NDGL + 1
        ELSE
          WRITE (NULOUT,*) ' POLES ARE COMPUTED AND WRITTEN '
          IDEB = 1
          IFIN = NDGL
        ENDIF

!         LONGITUDE.

        ZGELAM1=0.
        ZGELAM2=0.
        IF(LLPOLE) THEN
          INDEX=0
        ELSE
          INDEX=NLOEN(1)
          DO JLON = 1, NLOEN(1)
            ZGELAM1 = ZGELAM1 + GELAM (JLON+NSTAGP(   1))/NLOEN(1)
            ZGELAM2 = ZGELAM2 + GELAM (JLON+NSTAGP(NDGL))/NLOEN(1)
          ENDDO
        ENDIF
        DO JGL=IDEB,IFIN
          IOFF=NSTAGP(JGL)
          DO JLON=1,NLOEN(JGL)
            ZGELA(INDEX+JLON) = GELAM (JLON+IOFF)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO
        IF(.NOT.LLPOLE) THEN
          DO JLON=1,NLOEN(1)
            ZGELA(JLON)      =ZGELAM1
            ZGELA(INDEX+JLON)=ZGELAM2
          ENDDO
        ENDIF
        CALL FAIENC(IREP,NTRJSH,'SURF',1,'LONGITUDE   ',ZGELA,
     &              .FALSE.)

!         LATITUDE.

        ZGELAT1=0.
        ZGELAT2=0.
        IF(LLPOLE) THEN
          INDEX=0
        ELSE
          INDEX=NLOEN(1)
          DO JLON = 1, NLOEN(1)
            ZGELAT1 = ZGELAT1 + GELAT (JLON+NSTAGP(1))/NLOEN(1)
            ZGELAT2 = ZGELAT2 + GELAT (JLON+NSTAGP(NDGL))/NLOEN(1)
          ENDDO
        ENDIF
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZGELA(INDEX+JLON) = GELAT (JLON+NSTAGP(JGL))
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO
        IF(.NOT.LLPOLE) THEN
          DO JLON=1,NLOEN(1)
            ZGELA(JLON)      =ZGELAT1
            ZGELA(INDEX+JLON)=ZGELAT2
          ENDDO
        ENDIF
        CALL FAIENC(IREP,NTRJSH,'SURF',1,'LATITUDE    ',ZGELA,
     &              .FALSE.)
      ENDIF

!     ------------------------------------------------------------------
!*       10.   CLOSE FILES AND UPDATE WITNESS FILE.
!              -----------------------------------

      IF (LRFILAF) THEN
        CALL LFILAF(IREP,NTRJSH,.FALSE.)
      ENDIF
      CALL FAIRME(IREP,NTRJSH,'UNKNOWN')

      IF ((NSTEP.GE.0).AND.(CDCONF.EQ.'A'.OR.CDCONF.EQ.'F'.OR.
     &     CDCONF.EQ.'P'.OR.CDCONF.EQ.'X')) THEN
        OPEN (UNIT=NULHWF,FILE=CFNHWF,FORM='FORMATTED')
        REWIND(NULHWF)
        WRITE(CLINC,'(I4.4)') IINC
        WRITE(NULHWF,'(A4)') CLINC
        CLOSE(UNIT=NULHWF,STATUS='KEEP')
      ENDIF

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE WRMLPPASM
