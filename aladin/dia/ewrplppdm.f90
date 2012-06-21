      SUBROUTINE EWRPLPPDM(CDCONF)

!**** *EWRPLPPDM*  - WRITES OUT THE PRESSURE LEVEL POST-PROCESSED FIELDS
!                 OF ALADIN

!     PURPOSE.
!     --------
!        CODE IN GRIB FORMAT AND WRITE OUT TO AN ARPEGE FILE
!        THE PRESSURE LEVEL POST-PROCESSED FIELDS OF ALADIN

!**   INTERFACE.
!     ----------
!        *CALL* *EWRPLPPDM(CDCONF)

!        EXPLICIT ARGUMENTS :     CDCONF - CONFIGURATION OF CALL
!        --------------------


!        IMPLICIT ARGUMENTS :      THE SPECTRAL ARRAY.
!        --------------------      the post-processed array(s)

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        ESPVDUV  calculation of u and v from vor and div in spectral space

!     REFERENCE.
!     ----------
!        Documentation ARPEGE/aladin

!     AUTHOR.
!     -------
!        ION and M.Janousek

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 92-09 (Based on WRPLPP)
!        94-05-09 by R. Bubnova: a bell shape anti-snake filter
!        Modified : 95-06-12  F90-LD
!                   96-02-01 A. Horanyi, reordering of spectral arrays
!        Modified : 98-09-10 C. Fischer change name of passive tracers
!		    98-11-26 P.Neytchevi, Phasing call to *DIWRGRID*
!        Phased by M. Zitouni (98-12-10) : Remove MYSETA because it
!                                          was not used
!        Modified : 98-12-22 C. Fischer - remove LRPOLE
!        Modified : 99-02-12 JF Estrade - distributed I/O
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT   ,NPPPSH   ,NULFPOS
      USE YOMCT0   , ONLY : CFPNCF   ,NCONF    ,LFDBOP   ,
     &            LMDYPP   ,LMESSP   ,LOUTPUT
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDIM   , ONLY : NDGL     ,NDGLG    ,NDGSA    ,NDLON    ,
     &            NFLEV    ,NFPASS   ,NFLSUR   ,NMSMAX   ,NSMAX    ,
     &            NSPEC2   ,NS3D     ,NS2D     ,NSAUX    ,NUMP     ,
     &            NSPEC2G  ,NFLEVG   ,NFLEVL
      USE YOMLAP   , ONLY : MYMS
      USE YOMSP    , ONLY : SPAUX    ,SPVOR    ,SPDIV    ,SPT      ,
     &            SPQ      ,SPSV     ,SPSP
      USE YOMDYN   , ONLY : TSTEP
      USE YEMDYN   , ONLY : RBELL1   ,RBELL2
      USE YOMOP    , ONLY : CFNPL    ,CNMCA    ,LINC     ,MAXFIELD ,
     &            NAGDIO
      USE YOMPPC   , ONLY : M3DSPP   ,MPLEV    ,NO3DSP   ,NOPLEV   ,
     &            LMSLP    ,LMOVIE
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMVAR   , ONLY : NSIM4D
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NBDYSZ   ,NGPTOT   ,
     &            NGPTOTG
      USE YOMGC    , ONLY : GM
      USE YOMPPDY  , ONLY : CILIPDY  ,NFPPYU   ,NCOMPDY  ,NDYLSTP  ,
     &            LWPDYPP  ,LWPDYDI
      USE YEMLAP   , ONLY : NCPLM    ,NESM0
      USE YOMMP    , ONLY : MYPROC   ,NSTROUT

      IMPLICIT LOGICAL(L)

      CHARACTER*1 CDCONF
      CHARACTER CLFNSH*16,CLFCFIC*16
      CHARACTER CLPROC*3
      CHARACTER CLINC*4
      CHARACTER CLPAS*16
      CHARACTER*16 CLPARA(MAXFIELD)
      CHARACTER*8  CLTYP(MAXFIELD)
      INTEGER      KLEV(MAXFIELD)
      LOGICAL LLSCVA(NFPASS+1)
      REAL ZREEA(NGPTOT) , ZREEAG(NGPTOTG,NFLEV)
      REAL ZREEB3(NBDYSZ,NFLEV)
      REAL ZREEB2(NBDYSZ)
      REAL ZUCOM(NFLSUR,NSPEC2), ZVCOM(NFLSUR,NSPEC2)
      REAL ZSUCOM(NSPEC2),ZSVCOM(NSPEC2)
      REAL ZREEU(NBDYSZ,NFLEV)
      REAL ZREEV(NBDYSZ,NFLEV)
      REAL ZMREEU(NBDYSZ)
      REAL ZMREEV(NBDYSZ)
      REAL ZUPHYS(NGPTOT), ZVPHYS(NGPTOT)
      REAL ZUPHYSG(NGPTOTG,NFLEVG), ZVPHYSG(NGPTOTG,NFLEVG)
      REAL ZREAL(NGPTOT)
      REAL ZFPDAT(NSPEC2)
      INTEGER IDATEF(11)
      REAL ZVALCO(2+NDLON*(NDGLG+2),NFLEV)
      REAL ZZVALCO(2+NDLON*(NDGLG+2))
      CHARACTER CLNOMA*(16) (NFLEV)
      CHARACTER CLLNOM*(16)
      INTEGER ILNOMA (NFLEV)
      INTEGER ILONGD (NFLEV)

!     ------------------------------------------------------------------
!*       1.    PREPARATIONS.
!              --------------


!*       1.1   OPEN FILES.

      IF (MYPROC.LE.NSTROUT) THEN
        IF (LMOVIE) GOTO 130
        IREP=0
        CLFNSH=CFNPL
        IF (NSTEP.LT.0) THEN
          CLFNSH(10:10)='-'
          IINC=ABS(NSTEP)
        ELSEIF (NCONF/100.EQ.1) THEN
          IMTS=NINT(REAL(NSTEP)*TSTEP/60.)
          IINC=(IMTS/60)*100+MOD(IMTS,60)
        ELSEIF (LINC) THEN
          IINC=NINT(REAL(NSTEP)*TSTEP/3600.)
        ELSE
          IINC=NSTEP
        ENDIF
        WRITE(CLFNSH(7:9),'(I3.3)') NSIM4D
        WRITE(CLFNSH(11:14),'(I4.4)') IINC
        WRITE(CLPROC,'(I3.3)') MYPROC
        CLFCFIC=CLFNSH
        IF (MYPROC.NE.1) THEN
          CLFNSH=CLPROC//'_'//CLFCFIC
        ELSE
          CLFNSH=CLFCFIC
        ENDIF
        WRITE(UNIT=NULOUT,FMT='('' WRITE P-L. DATA ON FILE '',A16)')
     &        CLFNSH
        INBARP = NFLEVG * NS3D + NS2D
        INIMES = 1
        INBARI = 0
        CALL FAITOU(IREP,NPPPSH,.TRUE.,CLFNSH,'UNKNOWN',.TRUE.,.TRUE.,
     &              INIMES,INBARP,INBARI,CNMCA)
        CALL LFIMST(IREP,NPPPSH,.FALSE.)

!*       1.2   DECIDE ON SUITABLE TIME UNIT.

        ISEC=NSTEP*TSTEP

!      YEAR
        IDATEF(1) = NINDAT / 10000
!      MONTH
        IDATEF(2) = (NINDAT - 10000*IDATEF(1) ) / 100
!      DAY IN THE MONTH
        IDATEF(3) = NINDAT - 10000*IDATEF(1) - 100*IDATEF(2)
!      HOUR IN THE DAY   (0 OR 12)
        IDATEF(4) = NSSSSS / 3600
!      MINUTE IN THE HOUR  (0)
        IDATEF(5) = 0

        ISEC=ISEC/3600
        IF (ISEC.LE.0) THEN
!    ANALYSE INITIALISEE
          IDATEF(6) = 1
          IDATEF(7) = 0
          IDATEF(8) = 0
          IDATEF(9) = 1
        ELSE
!    PREVISION A N HEURES D ECHEANCE (OU A N JOURS)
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
        IDATEF(10) = 0
        IDATEF(11) = 0
        CALL FANDAR(IREP,NPPPSH,IDATEF)

!*         1.3   CHECK WHICH PARAMETRS REQUESTED.
 130    CONTINUE
        LLMSLP=.FALSE.
        LLVOR=.FALSE.
        LLDIV=.FALSE.
        LLTEMP=.FALSE.
        LLGEOP=.FALSE.
        LLVWND=.FALSE.
        LLSHUM=.FALSE.
        LLRHUM=.FALSE.
        IF (LMSLP) LLMSLP=.TRUE.
        DO JVAR=1,NFPASS
          LLSCVA(JVAR)=.FALSE.
        ENDDO
        DO J=1,NO3DSP
          IF(M3DSPP(J).EQ.129) LLGEOP=.TRUE.
          IF(M3DSPP(J).EQ.130) LLTEMP=.TRUE.
          IF(M3DSPP(J).EQ.133) LLSHUM=.TRUE.
          IF(M3DSPP(J).EQ.135) LLVWND=.TRUE.
          IF(M3DSPP(J).EQ.138) LLVOR=.TRUE.
          IF(M3DSPP(J).EQ.155) LLDIV=.TRUE.
          IF(M3DSPP(J).EQ.157) LLRHUM=.TRUE.
          DO JVAR=1,NFPASS
            IF(M3DSPP(J).EQ.(300+JVAR))      LLSCVA(JVAR)=.TRUE.
          ENDDO
        ENDDO
      ENDIF

!      -----------------------------------------------------------

!*       2.    WRITE DATA ON PRESSURE LEVELS.
!              ---------------------------------------

!*       2.0   A BELL SHAPE FILTER.

      DO JMLOC = 1, NUMP
        JM=MYMS(JMLOC)
        IF (LMESSP) THEN
          KM=JMLOC
        ELSE
          KM=JM
        ENDIF
        DO JN = 0, NCPLM(KM)-1
          ZARG =   REAL(JN)**2/REAL(NSMAX)**2 + REAL(JM)**2/
     &     REAL(NMSMAX)**2
          ZTLUM1 = EXP(-RBELL1*ZARG/2.)
          ZTLUM2 = EXP(-RBELL2*ZARG/2.)
          ISTART = NESM0(JM)+4*JN
          IEND   = ISTART + 3
          DO INDEX = ISTART, IEND
            DO JLEV  = 1, NOPLEV

              DO JFF   = 1, NSAUX
                SPAUX(JLEV,INDEX,JFF) = SPAUX(JLEV,INDEX,JFF)*ZTLUM1
              ENDDO

              SPT(JLEV,INDEX)   = SPT(JLEV,INDEX)*ZTLUM1
              SPQ(JLEV,INDEX)   = SPQ(JLEV,INDEX)*ZTLUM1
              SPDIV(JLEV,INDEX) = SPDIV(JLEV,INDEX)*ZTLUM1

            ENDDO

            SPSP(INDEX) = SPSP(INDEX)*ZTLUM2

          ENDDO
        ENDDO
      ENDDO


!*       2.1   CODE AND WRITE OUT GEOPOTENTIAL.

      IPARAM=0
      IMOVIE=0

      IF (LLGEOP) THEN
        CALL ESPEREEDM(NFLSUR,NFLEV,SPAUX(1,1,1),ZREEB3)
        DO JLEV=1, NOPLEV
          IPARAM=IPARAM+1
          IMOVIE=IMOVIE+1
          ZREEA(1:NGPTOT) = ZREEB3(1:NGPTOT,JLEV)
          IF (LMOVIE) THEN
            DO JSP=1,NSPEC2
              ZFPDAT(JSP)=SPAUX(JLEV,JSP,1)
            ENDDO
            CALL EWMOVIEDM('GEOPOTENTIAL',JLEV,ZFPDAT,IMOVIE,0)
          ELSE
            IOPROC=NAGDIO(1,IPARAM)
            IF (MYPROC.NE.IOPROC) THEN
              CLTYP(IPARAM)='P'
              KLEV(IPARAM)=MPLEV(JLEV)
              CLPARA(IPARAM)='GEOPOTENTIEL'
              CALL DIWRGRID(IOPROC,IPARAM,0,NGPTOT,ZREEA)
              WRITE(NULOUT,*) ' GEOPOTENTIAL PLEV ',JLEV,
     &         ' SEND BY ', MYPROC,' TO IOPROC ',IOPROC
            ELSE
                ZREEAG(1:NGPTOT,JLEV)=ZREEA(1:NGPTOT)
            ENDIF
          ENDIF
        ENDDO
      ENDIF

!*       2.2   CODE AND WRITE OUT TEMPERATURE.

      IF (LLTEMP) THEN
        CALL ESPEREEDM(NFLSUR,NFLEV,SPT,ZREEB3)
        DO JLEV=1, NOPLEV
          IPARAM=IPARAM+1
          IMOVIE=IMOVIE+1
           ZREEA(1:NGPTOT) = ZREEB3(1:NGPTOT,JLEV)
          IF (LMOVIE) THEN
            DO JSP=1,NSPEC2
              ZFPDAT(JSP)=SPT(JLEV,JSP)
            ENDDO
            CALL EWMOVIEDM('TEMPERATURE',JLEV,ZFPDAT,IMOVIE,0)
          ELSE
            IOPROC=NAGDIO(1,IPARAM)
            IF (MYPROC.NE.IOPROC) THEN
              CLTYP(IPARAM)='P'
              KLEV(IPARAM)=MPLEV(JLEV)
              CLPARA(IPARAM)='TEMPERATURE'
              CALL DIWRGRID(IOPROC,IPARAM,0,NGPTOT,ZREEA)
              WRITE(NULOUT,*) ' TEMPERATURE PLEV ',JLEV,
     &         ' SEND BY ', MYPROC,' TO IOPROC ',IOPROC
            ELSE
                ZREEAG(1:NGPTOT,JLEV)=ZREEA(1:NGPTOT)
            ENDIF
          ENDIF
        ENDDO
      ENDIF

!*       2.3   CODE AND WRITE OUT SPECIFIC HUMIDITY.

      IF (LLSHUM) THEN
        CALL ESPEREEDM(NFLSUR,NFLEV,SPQ,ZREEB3)
        DO JLEV=1, NOPLEV
          IPARAM=IPARAM+1
          IMOVIE=IMOVIE+1
          ZREEA(1:NGPTOT) = ZREEB3(1:NGPTOT,JLEV)
          IF (LMOVIE) THEN
            DO JSP=1,NSPEC2
              ZFPDAT(JSP)=SPQ(JLEV,JSP)
            ENDDO
            CALL EWMOVIEDM('SPECIFIC HUMIDITY',JLEV,ZFPDAT,IMOVIE,0)
          ELSE
            IOPROC=NAGDIO(1,IPARAM)
            IF (MYPROC.NE.IOPROC) THEN
              CLTYP(IPARAM)='P'
              KLEV(IPARAM)=MPLEV(JLEV)
              CLPARA(IPARAM)='HUMI_SPECIFIQUE'
              CALL DIWRGRID(IOPROC,IPARAM,0,NGPTOT,ZREEA)
              WRITE(NULOUT,*) ' SPECIFIC HUMIDITY PLEV ',JLEV,
     &         ' SEND BY ', MYPROC,' TO IOPROC ',IOPROC
            ELSE
                ZREEAG(1:NGPTOT,JLEV)=ZREEA(1:NGPTOT)
            ENDIF
          ENDIF
        ENDDO
      ENDIF

!*       2.4   CODE AND WRITE OUT VERTICAL VELOCITY.

      IF (LLVWND) THEN
        CALL ESPEREEDM(NFLSUR,NFLEV,SPAUX(1,1,3),ZREEB3)
        DO JLEV=1, NOPLEV
          IPARAM=IPARAM+1
          IMOVIE=IMOVIE+1
          ZREEA(1:NGPTOT) = ZREEB3(1:NGPTOT,JLEV)
          IF (LMOVIE) THEN
            DO JSP=1,NSPEC2
              ZFPDAT(JSP)=SPAUX(JLEV,JSP,3)
            ENDDO
            CALL EWMOVIEDM('VERTICAL VELOCITY',JLEV,ZFPDAT,IMOVIE,0)
          ELSE
            IOPROC=NAGDIO(1,IPARAM)
            IF (MYPROC.NE.IOPROC) THEN
              CLTYP(IPARAM)='P'
              KLEV(IPARAM)=MPLEV(JLEV)
              CLPARA(IPARAM)='VITESSE_VERTICALE'
              CALL DIWRGRID(IOPROC,IPARAM,0,NGPTOT,ZREEA)
              WRITE(NULOUT,*) ' VITESSE_VERTICALE PLEV ',JLEV,
     &         ' SEND BY ', MYPROC,' TO IOPROC ',IOPROC
            ELSE
                ZREEAG(1:NGPTOT,JLEV)=ZREEA(1:NGPTOT)
            ENDIF
          ENDIF
        ENDDO
      ENDIF

!*       2.5   CODE AND WRITE OUT RELATIVE HUMIDITY.

      IF (LLRHUM) THEN
        CALL ESPEREEDM(NFLSUR,NFLEV,SPAUX(1,1,2),ZREEB3)
        DO JLEV=1, NOPLEV
          IPARAM=IPARAM+1
          IMOVIE=IMOVIE+1
          ZREEA(1:NGPTOT) = ZREEB3(1:NGPTOT,JLEV)
          IF (LMOVIE) THEN
            DO JSP=1,NSPEC2
              ZFPDAT(JSP)=SPAUX(JLEV,JSP,2)
            ENDDO
            CALL EWMOVIEDM('RELATIVE HUMIDITY',JLEV,ZFPDAT,IMOVIE,0)
          ELSE
            IOPROC=NAGDIO(1,IPARAM)
            IF (MYPROC.NE.IOPROC) THEN
              CLTYP(IPARAM)='P'
              KLEV(IPARAM)=MPLEV(JLEV)
              CLPARA(IPARAM)='HUMI_RELATIVE'
              CALL DIWRGRID(IOPROC,IPARAM,0,NGPTOT,ZREEA)
              WRITE(NULOUT,*) ' RELATIVE HUMIDITY PLEV ',JLEV,
     &         ' SEND BY ', MYPROC,' TO IOPROC ',IOPROC
            ELSE
                ZREEAG(1:NGPTOT,JLEV)=ZREEA(1:NGPTOT)
            ENDIF
          ENDIF
        ENDDO
      ENDIF

!*      2.6   CODE AND WRITE OUT WIND COMPONENTS

!   (PHYSICAL WIND COMPONENTS IN THE ORIGINAL ARPEGE/aladin COORDINATE SYSTEM)


      IF (LLVOR .AND. LLDIV) THEN
        CALL ESPVDUV(CDCONF,NFLSUR,NFLEV,SPVOR,SPDIV,
     &   ZUCOM,ZVCOM)
        CALL ESPEREEDM(NFLSUR,NFLEV,ZUCOM,ZREEU)
        CALL ESPEREEDM(NFLSUR,NFLEV,ZVCOM,ZREEV)
        IF (.NOT.LMOVIE) THEN
          DO JLEV=1, NOPLEV
            ZUPHYS(1:NGPTOT) = ZREEU(1:NGPTOT,JLEV)
     &           *GM(1:NGPTOT)
            ZVPHYS(1:NGPTOT) = ZREEV(1:NGPTOT,JLEV)
     &           *GM(1:NGPTOT)
            IOPROC=NAGDIO(1,IPARAM)
            IF (MYPROC.NE.IOPROC) THEN
              IPARAM=IPARAM+1
              CLTYP(IPARAM)='P'
              KLEV(IPARAM)=MPLEV(JLEV)
              CLPARA(IPARAM)='WIND_U_COMPONENT'
              CALL DIWRGRID(IOPROC,IPARAM,0,NGPTOT,ZUPHYS)
              WRITE(NULOUT,*) ' WIND_U_COMPONENT PLEV ',JLEV,
     &         ' SEND BY ', MYPROC,' TO IOPROC ',IOPROC
              IPARAM=IPARAM+1
              CLTYP(IPARAM)='P'
              KLEV(IPARAM)=MPLEV(JLEV)
              CLPARA(IPARAM)='WIND_V_COMPONENT'
              CALL DIWRGRID(IOPROC,IPARAM,0,NGPTOT,ZVPHYS)
              WRITE(NULOUT,*) ' WIND_V_COMPONENT PLEV ',JLEV,
     &         ' SEND BY ', MYPROC,' TO IOPROC ',IOPROC
            ELSE
                ZUPHYSG(1:NGPTOT,JLEV)=ZUPHYS(1:NGPTOT)
                ZVPHYSG(1:NGPTOT,JLEV)=ZVPHYS(1:NGPTOT)
            ENDIF
          ENDDO
        ELSE
          ZMREEU=0.
          DO JLEV=1, NOPLEV
            IMOVIE=IMOVIE+1
            ZMREEU(1:NGPTOT) = ZREEU(1:NGPTOT,JLEV)
     &           *GM(1:NGPTOT)
            CALL EREESPEDM(1,1,ZSUCOM,ZMREEU)    
            DO JSP=1,NSPEC2
              ZFPDAT(JSP)=ZSUCOM(JSP)
            ENDDO
            CALL EWMOVIEDM('WIND U COMPONENT',JLEV,ZFPDAT,IMOVIE,0)
          ENDDO
!C
          ZMREEV=0.
          DO JLEV=1, NOPLEV
            IMOVIE=IMOVIE+1
            ZMREEV(1:NGPTOT) = ZREEV(1:NGPTOT,JLEV)
     &           *GM(1:NGPTOT)
            CALL EREESPEDM(1,1,ZSVCOM,ZMREEV)
            DO JSP=1,NSPEC2
              ZFPDAT(JSP)=ZSVCOM(JSP)
            ENDDO
            CALL EWMOVIEDM('WIND V COMPONENT',JLEV,ZFPDAT,IMOVIE,0)
          ENDDO
        ENDIF
      ENDIF

!*       2.7   CODE AND WRITE OUT MEAN SEA LEVEL PRESSURE.

      IF (LLMSLP) THEN
        IPARAM=IPARAM+1
        IMOVIE=IMOVIE+1
        CALL ESPEREEDM(1,1,SPSP,ZREEA)
        IF (LMOVIE) THEN
          DO JSP=1,NSPEC2
            ZFPDAT(JSP)=SPSP(JSP)
          ENDDO
          CALL EWMOVIEDM('SEA PRESSURE',-1,ZFPDAT,IMOVIE,0)
        ELSE
            IOPROC=NAGDIO(1,IPARAM)
            IF (MYPROC.NE.IOPROC) THEN
              CLTYP(IPARAM)='MSL'
              KLEV(IPARAM)=1
              CLPARA(IPARAM)='PRESSURE'
              CALL DIWRGRID(IOPROC,IPARAM,0,NGPTOT,ZREEA)
              WRITE(NULOUT,*) ' PRESSURE ',
     &         ' SEND BY ', MYPROC,' TO IOPROC ',IOPROC
            ELSE
                ZREEAG(1:NGPTOT,1)=ZREEA(1:NGPTOT)
            ENDIF
        ENDIF
      ENDIF

!*       2.8   CODE AND WRITE OUT SCALAR VARIABLES.

      DO JVAR=1,NFPASS
        IF (LLSCVA(JVAR)) THEN
          WRITE(UNIT=CLPAS,FMT='(''#'',I3.3,''.SCALAR '')') JVAR
          CALL ESPEREEDM(NFLSUR,NFLEV,SPSV,ZREEB3)
          DO JLEV=1, NOPLEV
           IPARAM=IPARAM+1
           ZREEA(1:NGPTOT) = ZREEB3(1:NGPTOT,JLEV)
          IF (LMOVIE) THEN
! NOT IMPLEMENTED
          ELSE
            IOPROC=NAGDIO(1,IPARAM)
            IF (MYPROC.NE.IOPROC) THEN
              CLTYP(IPARAM)='P'
              KLEV(IPARAM)=MPLEV(JLEV)
              CLPARA(IPARAM)=CLPAS
              CALL DIWRGRID(IOPROC,IPARAM,0,NGPTOT,ZREEA)
              WRITE(NULOUT,*) ' PASSIVE VAR PLEV ',JLEV,
     &         ' SEND BY ', MYPROC,' TO IOPROC ',IOPROC
            ELSE
                ZREEAG(1:NGPTOT,JLEV)=ZREEA(1:NGPTOT)
            ENDIF
          ENDIF
          ENDDO
        ENDIF
      ENDDO

!--------------------------------------------------------------------
!*    6.0- WRITE ON FILE MODERN DYN. MET. POST-PROCESSED FIELDS


!JFE  NOT IMPLEMENTED
!JFE  some print out first
!JFE  IF ( LMDYPP .AND. LWPDYDI .AND. NCOMPDY.GT.0 ) THEN
!JFE    CALL PP2DIOD
!JFE  ENDIF

!JFE  IF ( LMDYPP .AND. LWPDYPP ) THEN

!JFE    IF ( NCOMPDY.EQ.0 ) THEN
!JFE      WRITE (NULOUT,*) ' '
!JFE      WRITE (NULOUT,*) ' WR-pp - 2D DYN. MET FIELDS : ',
!JFE &     ' THEY SHOULD GO ON FILE BUT HAVE NOT BEEN COMPUTED '
!JFE      WRITE (NULOUT,*) ' '

!JFE    ELSE
!JFE      WRITE (NULOUT,*) ' '
!JFE      WRITE (NULOUT,*) ' WRpp - 2D DYN MET FIELDS TO BE WRITTEN'
!JFE      WRITE (NULOUT,*) ' COMPUTED AT TIME STEP ',NDYLSTP
!JFE      WRITE (NULOUT,*) ' CURRENT STEP : ',NSTEP
!JFE      WRITE (NULOUT,*) ' '

!JFE      IF (LMOVIE) THEN
!JFE  NOT IMPLEMENTED
!JFE      ELSEIF ( LFDBOP ) THEN
!JFE  NOT IMPLEMENTED
!JFE      ELSE
!JFE        IDEB = 1
!JFE        IFIN = NDGL

!JFE        DO JFDY = 1, NFPPYU

!JFE          INDEX = NLOEN(1)
!JFE          ZXPDY1 = 0.
!JFE          ZXPDY2 = 0.
!JFE          DO JLON = 1, NLOEN(1)
!JFE            ZXPDY1 = ZXPDY1 + XPPMDY(JLON+NSTAGP(1),JFDY)/NLOEN(1)
!JFE            ZXPDY2 = ZXPDY2 + XPPMDY(JLON+NSTAGP(NDGL),JFDY)/
!JFE &           NLOEN(1)
!JFE          ENDDO

!JFE          DO JGL = IDEB, IFIN
!JFE            DO JLON = 1, NLOEN(JGL)
!JFE              ZREAL(INDEX+JLON) = XPPMDY(JLON+NSTAGP(JGL),JFDY)
!JFE            ENDDO
!JFE            INDEX = INDEX + NLOEN(JGL)
!JFE          ENDDO
!JFE          DO JLON = 1, NLOEN(1)
!JFE            ZREAL(JLON) = ZXPDY1
!JFE            ZREAL(INDEX+JLON) = ZXPDY2
!JFE          ENDDO

!JFE          IFLD = NPDYRQ( JFDY )
!JFE          WRITE (NULOUT,*) ' WRITE FIELD ',JFDY,' : ',
!JFE &         CILIPDY(IFLD)
!JFE          CALL FAIENC (IREP,NPPPSH,'DM2D',1,CILIPDY(IFLD),
!JFE &         ZREAL,.FALSE.)

!JFE        ENDDO
!JFE      ENDIF
!JFE    ENDIF

!JFE  ENDIF

!     ------------------------------------------------------------------
      NGMOV=IMOVIE
      NGPAR=IPARAM

      IF (LMOVIE) THEN
         CALL EWMOVIEDM (' ',JLEV,ZDUM,NGMOV,1)
      ELSE
        DO IFLD=1,NGPAR
          IOPROC=NAGDIO(1,IFLD)
          IF (MYPROC.EQ.IOPROC) THEN
            CALL DIWRGRID(IOPROC,JFLD,1,IDIMG,ZREEAG(1,IFLD))
            CALL FACOND (IREP,NTRJSH,CLTYP(IFLD),KLEV(IFLD),
     &                 CLPARA(IFLD),ZREEAG(1,IFLD),.FALSE.,
     &                 CLNOMA(IFLD),ILNOMA(IFLD),
     &                 ZVALCO(1,IFLD),ILONGD(IFLD))
            IF (MYPROC.NE.1)
     &      CALL DICOMOUT(CLNOMA(IFLD),ILNOMA(IFLD),ZVALCO(1,IFLD),
     &                    ILONGD(IFLD),ILONGD(IFLD),IFLD)
            IF(LOUTPUT)
     &      WRITE(NULOUT,'(2X,A,A,I3.3,'' WRITTEN TO ARPEGE FILE '')')
     &      CLTYP(JFLD),CLPARA(JFLD),KLEV(JFLD)
          ENDIF
        ENDDO
      ENDIF

      IF (.NOT.LMOVIE) THEN
        JDIM=2+NDLON*(NDGLG+2)
        IF (MYPROC.EQ.1) THEN
          DO IFL=1,NGPAR
            IF (NAGDIO(1,IFL).NE.1)
     &      CALL DICOMOUT(CLNOMA(IFL),ILNOMA(IFL),ZVALCO(1,IFL),
     &                    ILONGD(IFL),JDIM,IFL)
            CLLNOM=CLNOMA(IFL)
            ZZVALCO=0.
            ZZVALCO(1:ILONGD(IFL))=ZVALCO(1:ILONGD(IFL),IFL)
            CALL FAISAN (IREP,NTRJSH,CLLNOM(1:ILNOMA(IFL)),
     &                   ZZVALCO,ILONGD(IFL))
          ENDDO
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       3.    CLOSE  FILES.
!              -------------

      IF (LMOVIE) THEN
! NOTHING TO DO
      ELSE
        IF(MYPROC.LE.NSTROUT) THEN
          IF (LRFILAF.AND.MYPROC.EQ.1) THEN
            CALL LFILAF(IREP,NPPPSH,.FALSE.)
          ENDIF
          IF (MYPROC.EQ.1) THEN
            CALL FAIRME(IREP,NPPPSH,'KEEP')
          ELSE
            CALL FAIRME(IREP,NPPPSH,'DELETE')
          ENDIF
        ENDIF 
      ENDIF 

      IF(MYPROC.EQ.1) THEN
        IF (NSTEP.GE.0) THEN
          OPEN (UNIT=NULFPOS,FILE=CFPNCF,FORM='FORMATTED')
          REWIND(NULFPOS)
          WRITE(CLINC,'(I4.4)') IINC
          WRITE(NULFPOS,'(A4)') CLINC
          CLOSE(UNIT=NULFPOS,STATUS='KEEP')
        ENDIF
      ENDIF
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EWRPLPPDM
