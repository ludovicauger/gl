      SUBROUTINE WRPLPPADM(CDCONF)

!**** *WRPLPPADM*  - WRITES OUT THE PRESSURE LEVEL POST-PROCESSED FIELDS

!     PURPOSE.
!     --------
!        CODE IN GRIB FORMAT AND WRITE OUT TO
!     AN ARPEGE FILE, THE PRESSURE LEVEL POST-PROCESSED FIELDS.

!**   INTERFACE.
!     ----------
!        *CALL* *WRPLPPADM(CDCONF)

!        EXPLICIT ARGUMENTS :     CDCONF - CONFIGURATION OF CALL
!        --------------------


!        IMPLICIT ARGUMENTS :      THE SPECTRAL ARRAY.
!        --------------------      the post-processed array(s)

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        WMOVIEDM translates from spec to gd pt and writes out result

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        MATS HAMRUD *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-06-20 (From WRPLPP)
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!                   97-01-29 JPh. Piedelievre - Distributed Memory Version
!     -----------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT   ,NPPPSH
      USE YOMCT0   , ONLY : NCONF    ,LOUTPUT
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDIM   , ONLY : NFLEV    ,NFPASS   ,NSPEC2G  ,NSPEC2   ,
     &            NS3D     ,NS2D     ,NFLEVG   ,NDLON    ,NDGLG    ,
     &            NSEFRE
      USE YOMLAP   , ONLY : NVALUE   ,RLAPIN
      USE YOMSP    , ONLY : SPAUX    ,SPVOR    ,SPDIV    ,SPT      ,
     &            SPQ      ,SPSV     ,SPSP
      USE YOMDYN   , ONLY : TSTEP
      USE YOMGRB   , ONLY : NGRBZ    ,NGRBT    ,NGRBQ    ,NGRBW    ,
     &            NGRBVO   ,NGRBD    ,NGRBR
      USE YOMOP    , ONLY : CFNPL    ,CNMCA    ,LINC     ,MAXFIELD ,
     &            NASPIO
      USE YOMPPC   , ONLY : M3DSPP   ,MPLEV    ,NO3DSP   ,NOPLEV   ,
     &            LMSLP    ,LMOVIE
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMVAR   , ONLY : NSIM4D
      USE YOMMP    , ONLY : MYPROC   ,MYSETA   ,NSTROUT
      USE YOMMPG   , ONLY : NPOSSP

      IMPLICIT LOGICAL(L)

      CHARACTER*1  CDCONF
      CHARACTER*4  CLPREF
      CHARACTER*16 CLFNSH,CLFLNAM,CLPAS,CLFCFIC
      CHARACTER CLPROC*3
      CHARACTER*16 CLPARA(MAXFIELD)
      CHARACTER*8  CLTYP(MAXFIELD)
      INTEGER      KLEV(MAXFIELD)
      INTEGER IDATEF(11)
      INTEGER ILMO(12)
      LOGICAL LLSCVA(NFPASS+1)
      REAL ZFPDAT(NSPEC2)
      REAL ZSPECG(NSPEC2G,NOPLEV)
      REAL ZDATA(NSEFRE)
!JPH  REAL ZREAL(NDLON*(NDGL+2))

      REAL ZVALCO(2+NDLON*(NDGLG+2),NOPLEV)
      REAL ZZVALCO(2+NDLON*(NDGLG+2))
      CHARACTER CLNOMA*(16) (NOPLEV)
      CHARACTER CLLNOM*(16)
      INTEGER ILNOMA (NOPLEV)
      INTEGER ILONGD (NOPLEV)
#include "fcttim.h"


!     ------------------------------------------------------------------

!*       1.    PREPARATIONS.
!              --------------

      CLNOMA=""

      WRITE(NULOUT,*)' ------------'
      WRITE(NULOUT,*)' IN WRPLPPADM'
      WRITE(NULOUT,*)' ------------'
      WRITE(NULOUT,*)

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
        WRITE(UNIT=NULOUT,FMT=
     &   '('' WRITE P-L. DATA ON FILE '',A16)') CLFNSH
        INBARP = NFLEVG * NS3D + NS2D
        INIMES = 1
        INBARI = 0
        CALL FAITOU(IREP,NPPPSH,.TRUE.,CLFNSH,'UNKNOWN',.TRUE.,
     &   .TRUE.,INIMES,INBARP,INBARI,CNMCA)
        CALL LFIMST(IREP,NPPPSH,.FALSE.)

!*       1.2   DECIDE ON SUITABLE TIME UNIT.
        IMNUM=2**16-1
        ISEC=NSTEP*TSTEP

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
!  PREVISION A N HEURES D ECHEANCE (OU A N JOURS)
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

!*       1.3   CHECK WHICH PARAMETRS REQUESTED.
 130    CONTINUE
        LLMSLP=.FALSE.
        LLVOR=.FALSE.
        LLDIV=.FALSE.
        LLTEMP=.FALSE.
        LLGEOP=.FALSE.
        LLVWND=.FALSE.
        LLSHUM=.FALSE.
        LLRHUM=.FALSE.
        DO JVAR=1,NFPASS
          LLSCVA(JVAR)=.FALSE.
        ENDDO
        IF(LMSLP) LLMSLP=.TRUE.
        DO J=1,NO3DSP
          IF (M3DSPP(J).EQ.NGRBZ)  LLGEOP=.TRUE.
          IF (M3DSPP(J).EQ.NGRBT)  LLTEMP=.TRUE.
          IF (M3DSPP(J).EQ.NGRBQ)  LLSHUM=.TRUE.
          IF (M3DSPP(J).EQ.NGRBW)  LLVWND=.TRUE.
          IF (M3DSPP(J).EQ.NGRBVO) LLVOR=.TRUE.
          IF (M3DSPP(J).EQ.NGRBD)  LLDIV=.TRUE.
          IF (M3DSPP(J).EQ.NGRBR)  LLRHUM=.TRUE.
          DO JVAR=1,NFPASS
            IF (M3DSPP(J).EQ.(300+JVAR)) LLSCVA(JVAR)=.TRUE.
          ENDDO
        ENDDO
      ENDIF

!      -----------------------------------------------------------

!*       2.    WRITE SPECTRAL DATA ON PRESSURE LEVELS.
!              ---------------------------------------

      IPARAM=0
      IMOVIE=0
! up to now post-processed pressure levels are not level distributed 
! Need NPROCB=1 NAMPAR0 -> YOMMPP etc...
! SO, AT THAT STAGE,  NOPLEVG=NOPLEVL=NOPLEV AND JLEVG=JLEVL=JLEV
      NOPLEVG=NOPLEV

!*       2.1   CODE AND WRITE OUT GEOPOTENTIAL.
      IF (LLGEOP) THEN
        IPARAM=IPARAM+1
        IMOVIE=IMOVIE+1
        DO JLEV=1,NOPLEV
          JLEVG=JLEV
          DO JSP=1,NSPEC2
            ZFPDAT(JSP)=SPAUX(JLEV,JSP,1)
          ENDDO
          IF (LMOVIE) THEN
             CALL WMOVIEDM ('GEOPOTENTIAL',JLEV,ZFPDAT,IMOVIE,0)
          ELSE
            IOPROC=NASPIO(1,IPARAM)
            IF (MYPROC.NE.IOPROC) THEN
              CLTYP(IPARAM)='P'
              KLEV(IPARAM)=MPLEV(JLEV)
              CLPARA(IPARAM)='GEOPOTENTIEL'
              CALL DIWRSPE(IOPROC,IPARAM,0,JLEVG,NSPEC2,ZFPDAT)
              WRITE(NULOUT,*) ' GEOPOTENTIAL PLEV ',JLEVG,
     &         ' SEND BY ', MYPROC,' TO IOPROC ',IOPROC
            ELSE
              IND=1
              DO JSP=NPOSSP(MYSETA),NPOSSP(MYSETA+1)-1
                ZSPECG(JSP,JLEVG)=ZFPDAT(IND)
                IND=IND+1
              ENDDO
            ENDIF
          ENDIF
        ENDDO
      ENDIF

!*       2.2   CODE AND WRITE OUT TEMPERATURE.
      IF (LLTEMP) THEN
        IPARAM=IPARAM+1
        IMOVIE=IMOVIE+1
        DO JLEV=1,NOPLEV
          JLEVG=JLEV
          DO JSP=1,NSPEC2
            ZFPDAT(JSP)=SPT(JLEV,JSP)
          ENDDO
          IF (LMOVIE) THEN
             CALL WMOVIEDM ('TEMPERATURE',JLEV,ZFPDAT,IMOVIE,0)
          ELSE
            IOPROC=NASPIO(1,IPARAM)
            IF (MYPROC.NE.IOPROC) THEN
              CLTYP(IPARAM)='P'
              KLEV(IPARAM)=MPLEV(JLEV)
              CLPARA(IPARAM)='TEMPERATURE'
              CALL DIWRSPE(IOPROC,IPARAM,0,JLEVG,NSPEC2,ZFPDAT)
              WRITE(NULOUT,*) ' TEMPERATURE PLEV ',JLEVG,
     &         ' SEND BY ', MYPROC,' TO IOPROC ',IOPROC
            ELSE
              IND=1
              DO JSP=NPOSSP(MYSETA),NPOSSP(MYSETA+1)-1
                ZSPECG(JSP,JLEVG)=ZFPDAT(IND)
                IND=IND+1
              ENDDO
            ENDIF
          ENDIF
        ENDDO
      ENDIF

!*       2.3   CODE AND WRITE OUT SPECIFIC HUMIDITY.
      IF (LLSHUM) THEN
        IPARAM=IPARAM+1
        IMOVIE=IMOVIE+1
        DO JLEV=1,NOPLEV
          JLEVG=JLEV
          DO JSP=1,NSPEC2
            ZFPDAT(JSP)=SPQ(JLEV,JSP)
          ENDDO
          IF (LMOVIE) THEN
             CALL WMOVIEDM ('SPECIFIC HUMIDITY',JLEV,ZFPDAT,IMOVIE,0)
          ELSE
            IOPROC=NASPIO(1,IPARAM)
            IF (MYPROC.NE.IOPROC) THEN
              CLTYP(IPARAM)='P'
              KLEV(IPARAM)=MPLEV(JLEV)
              CLPARA(IPARAM)='HUMI_SPECIFIQUE'
              CALL DIWRSPE(IOPROC,IPARAM,0,JLEVG,NSPEC2,ZFPDAT)
              WRITE(NULOUT,*) ' SPECIFIC HUMIDITY PLEV ',JLEVG,
     &         ' SEND BY ', MYPROC,' TO IOPROC ',IOPROC
            ELSE
              IND=1
              DO JSP=NPOSSP(MYSETA),NPOSSP(MYSETA+1)-1
                ZSPECG(JSP,JLEVG)=ZFPDAT(IND)
                IND=IND+1
              ENDDO
            ENDIF
          ENDIF
        ENDDO
      ENDIF

!*       2.4   CODE AND WRITE OUT VERTICAL VELOCITY.
      IF (LLVWND) THEN
        IPARAM=IPARAM+1
        IMOVIE=IMOVIE+1
        DO JLEV=1,NOPLEV
          JLEVG=JLEV
          DO JSP=1,NSPEC2
            ZFPDAT(JSP)=SPAUX(JLEV,JSP,3)
          ENDDO
          IF (LMOVIE) THEN
             CALL WMOVIEDM ('VERTICAL VELOCITY',JLEV,ZFPDAT,IMOVIE,0)
          ELSE
            IOPROC=NASPIO(1,IPARAM)
            IF (MYPROC.NE.IOPROC) THEN
              CLTYP(IPARAM)='P'
              KLEV(IPARAM)=MPLEV(JLEV)
              CLPARA(IPARAM)='VITESSE_VERTICALE'
              CALL DIWRSPE(IOPROC,IPARAM,0,JLEVG,NSPEC2,ZFPDAT)
              WRITE(NULOUT,*) ' VERTICAL VELOCITY PLEV ',JLEVG,
     &         ' SEND BY ', MYPROC,' TO IOPROC ',IOPROC
            ELSE
              IND=1
              DO JSP=NPOSSP(MYSETA),NPOSSP(MYSETA+1)-1
                ZSPECG(JSP,JLEVG)=ZFPDAT(IND)
                IND=IND+1
              ENDDO
            ENDIF
          ENDIF
        ENDDO
      ENDIF

!*       2.5   CODE AND WRITE OUT STREAM FUNCTION
      IF (LLVOR) THEN
        IPARAM=IPARAM+1
        IMOVIE=IMOVIE+1
        DO JLEV=1,NOPLEV
          JLEVG=JLEV
          DO JSP=1,NSPEC2
            ZFPDAT(JSP)=SPVOR(JLEV,JSP)*RLAPIN(NVALUE(JSP))
          ENDDO
          IF (LMOVIE) THEN
             CALL WMOVIEDM ('STREAM FUNCTION',JLEV,ZFPDAT,IMOVIE,0)
          ELSE
            IOPROC=NASPIO(1,IPARAM)
            IF (MYPROC.NE.IOPROC) THEN
              CLTYP(IPARAM)='P'
              KLEV(IPARAM)=MPLEV(JLEV)
              CLPARA(IPARAM)='FONC.COURANT'
              CALL DIWRSPE(IOPROC,IPARAM,0,JLEVG,NSPEC2,ZFPDAT)
              WRITE(NULOUT,*) ' STREAM FUNCTION PLEV ',JLEVG,
     &         ' SEND BY ', MYPROC,' TO IOPROC ',IOPROC
            ELSE
              IND=1
              DO JSP=NPOSSP(MYSETA),NPOSSP(MYSETA+1)-1
                ZSPECG(JSP,JLEVG)=ZFPDAT(IND)
                IND=IND+1
              ENDDO
            ENDIF
          ENDIF
        ENDDO
      ENDIF

!*       2.6   CODE AND WRITE OUT POTENTIAL VELOCITY
      IF (LLDIV) THEN
        IPARAM=IPARAM+1
        IMOVIE=IMOVIE+1
        DO JLEV=1,NOPLEV
          JLEVG=JLEV
          DO JSP=1,NSPEC2
            ZFPDAT(JSP)=SPDIV(JLEV,JSP)*RLAPIN(NVALUE(JSP))
          ENDDO
          IF (LMOVIE) THEN
             CALL WMOVIEDM ('POT. VITESSE',JLEV,ZFPDAT,IMOVIE,0)
          ELSE
            IOPROC=NASPIO(1,IPARAM)
            IF (MYPROC.NE.IOPROC) THEN
              CLTYP(IPARAM)='P'
              KLEV(IPARAM)=MPLEV(JLEV)
              CLPARA(IPARAM)='POT.VITESSE'
              CALL DIWRSPE(IOPROC,IPARAM,0,JLEVG,NSPEC2,ZFPDAT)
              WRITE(NULOUT,*) ' POT. VITESSE    PLEV ',JLEVG,
     &         ' SEND BY ', MYPROC,' TO IOPROC ',IOPROC
            ELSE
              IND=1
              DO JSP=NPOSSP(MYSETA),NPOSSP(MYSETA+1)-1
                ZSPECG(JSP,JLEVG)=ZFPDAT(IND)
                IND=IND+1
              ENDDO
            ENDIF
          ENDIF
        ENDDO
      ENDIF

!*       2.7   CODE AND WRITE OUT RELATIVE HUMIDITY.
      IF (LLRHUM) THEN
        IPARAM=IPARAM+1
        IMOVIE=IMOVIE+1
        DO JLEV=1,NOPLEV
          JLEVG=JLEV
          DO JSP=1,NSPEC2
            ZFPDAT(JSP)=SPAUX(JLEV,JSP,2)
          ENDDO
          IF (LMOVIE) THEN
             CALL WMOVIEDM ('RELATIVE HUMIDITY',JLEV,ZFPDAT,IMOVIE,0)
          ELSE
            IOPROC=NASPIO(1,IPARAM)
            IF (MYPROC.NE.IOPROC) THEN
              CLTYP(IPARAM)='P'
              KLEV(IPARAM)=MPLEV(JLEV)
              CLPARA(IPARAM)='HUMI_RELATIVE'
              CALL DIWRSPE(IOPROC,IPARAM,0,JLEVG,NSPEC2,ZFPDAT)
              WRITE(NULOUT,*) ' RELATIVE HUMIDITY PLEV ',JLEVG,
     &         ' SEND BY ', MYPROC,' TO IOPROC ',IOPROC
            ELSE
              IND=1
              DO JSP=NPOSSP(MYSETA),NPOSSP(MYSETA+1)-1
                ZSPECG(JSP,JLEVG)=ZFPDAT(IND)
                IND=IND+1
              ENDDO
            ENDIF
          ENDIF
        ENDDO
      ENDIF

!*       2.8   CODE AND WRITE SEA PRESSURE.
      IF (LLMSLP) THEN
        IPARAM=IPARAM+1
        IMOVIE=IMOVIE+1
        DO JSP=1,NSPEC2
          ZFPDAT(JSP)=SPSP(JSP)
        ENDDO
        IF (LMOVIE) THEN
            CALL WMOVIEDM ('SEA PRESSURE',-1,ZFPDAT,IMOVIE,0)
        ELSE 
          IOPROC=NASPIO(1,IPARAM)
          IF (MYPROC.NE.IOPROC) THEN
            CLTYP(IPARAM)='MSL'
            KLEV(IPARAM)=1
            CLPARA(IPARAM)='PRESSURE'
            CALL DIWRSPE(IOPROC,IPARAM,0,0,NSPEC2,ZFPDAT)
            WRITE(NULOUT,*) ' SEA PRESSURE ',
     &       ' SEND BY ', MYPROC,' TO IOPROC ',IOPROC
          ELSE
            IND=1
            DO JSP=NPOSSP(MYSETA),NPOSSP(MYSETA+1)-1
              ZSPECG(JSP,1)=ZFPDAT(IND)
              IND=IND+1
            ENDDO
          ENDIF
        ENDIF
      ENDIF

!*       2.9   CODE AND WRITE OUT SCALAR VARIABLES.
      DO JVAR=1,NFPASS
        IF (LLSCVA(JVAR)) THEN
          WRITE(UNIT=CLPAS,FMT='(''SCALAIRE.'',I1)') JVAR
          IPARAM=IPARAM+1
          DO JLEV=1,NOPLEV
            JLEVG=JLEV
            DO JSP=1,NSPEC2
              ZFPDAT(JSP)=SPSV(JLEV,JSP,JVAR)
            ENDDO
            IF (LMOVIE) THEN
!JPH NOT IMPLEMENTED
            ELSE
              IOPROC=NASPIO(1,IPARAM)
              IF (MYPROC.NE.IOPROC) THEN
                CLTYP(IPARAM)='P'
                KLEV(IPARAM)=MPLEV(JLEV)
                CLPARA(IPARAM)='CLPAS'
                CALL DIWRSPE(IOPROC,IPARAM,0,JLEVG,NSPEC2,
     &           ZFPDAT)
                WRITE(NULOUT,*) '  '//CLPAS//' PLEV ',JLEVG,
     &           ' SEND BY ', MYPROC,' TO IOPROC ',IOPROC
              ELSE
                IND=1
                DO JSP=NPOSSP(MYSETA),NPOSSP(MYSETA+1)-1
                  ZSPECG(JSP,JLEVG)=ZFPDAT(IND)
                  IND=IND+1
                ENDDO
              ENDIF
            ENDIF
          ENDDO
        ENDIF
      ENDDO

!--------------------------------------------------------------------
!*    6.0- WRITE ON FILE MODERN DYN. MET. POST-PROCESSED FIELDS


!JPH NOT IMPLEMENTED
!     some print out first
!JPH      IF ( LMDYPP .AND. LWPDYDI .AND. NCOMPDY.GT.0 ) THEN
!JPH        CALL PP2DIOD
!JPH      END IF

!JPH      IF ( LMDYPP .AND. LWPDYPP ) THEN

!JPH        IF ( NCOMPDY.EQ.0 ) THEN
!JPH          WRITE (NULOUT,*) ' '
!JPH          WRITE (NULOUT,*) ' WR-pp - 2D DYN. MET FIELDS : ',
!JPH    W      ' THEY SHOULD GO ON FILE BUT HAVE NOT BEEN COMPUTED '
!JPH          WRITE (NULOUT,*) ' '

!JPH        ELSE
!JPH          WRITE (NULOUT,*) ' '
!JPH          WRITE (NULOUT,*) ' WRpp - 2D DYN MET FIELDS TO BE WRITTEN'
!JPH          WRITE (NULOUT,*) ' COMPUTED AT TIME STEP ',NDYLSTP
!JPH          WRITE (NULOUT,*) ' CURRENT STEP : ',NSTEP
!JPH          WRITE (NULOUT,*) ' '

!JPH          IF (LMOVIE) THEN
!JPH  NOT IMPLEMENTED
!JPH          ELSEIF ( LFDBOP ) THEN
!JPH  NOT IMPLEMENTED
!JPH          ELSE
!JPH            LLPOLE = LRPOLE .AND. NDGSA.LE.0
!JPH            IF ( LLPOLE ) THEN
!JPH              WRITE (NULOUT,*) ' POLES ARE WRITTEN '
!JPH              IDEB = 0
!JPH              IFIN = NDGL + 1
!JPH            ELSE
!JPH              WRITE (NULOUT,*) ' POLES ARE COMPUTED AND WRITTEN '
!JPH              IDEB = 1
!JPH              IFIN = NDGL
!JPH            END IF

!JPH            DO 610  JFDY = 1, NFPPYU

!JPH            IF ( LLPOLE ) THEN
!JPH              INDEX = 0
!JPH            ELSE
!JPH              INDEX = NLOEN(1)
!JPH              ZXPDY1 = 0.
!JPH              ZXPDY2 = 0.
!JPH              DO 612  JLON = 1, NLOEN(1)
!JPH              ZXPDY1 = ZXPDY1 + XPPMDY(JLON,JFDY,1)/NLOEN(1)
!JPH              ZXPDY2 = ZXPDY2 + XPPMDY(JLON,JFDY,NDGL)/NLOEN(1)
!JPH 612          CONTINUE
!JPH            END IF

!JPH            DO 614  JGL = IDEB, IFIN
!JPH            DO 616  JLON = 1, NLOEN(JGL)
!JPH            ZREAL(INDEX+JLON) = XPPMDY(JLON,JFDY,JGL)
!JPH 616        CONTINUE
!JPH            INDEX = INDEX + NLOEN(JGL)
!JPH 614        CONTINUE
!JPH            IF ( .NOT.LLPOLE ) THEN
!JPH              DO 618  JLON = 1, NLOEN(1)
!JPH              ZREAL(JLON) = ZXPDY1
!JPH              ZREAL(INDEX+JLON) = ZXPDY2
!JPH 618          CONTINUE
!JPH            END IF

!JPH            IFLD = NPDYRQ( JFDY )
!JPH            WRITE (NULOUT,*) ' WRITE FIELD ',JFDY,' : ',
!JPH    W        CILIPDY(IFLD)
!JPH            CALL FAIENC (IREP,NPPPSH,'DM2D',1,CILIPDY(IFLD),
!JPH    W        ZREAL,.FALSE.)

!JPH 610        CONTINUE
!JPH          END IF
!JPH        END IF

!JPH      END IF

!     ------------------------------------------------------------------
      NGMOV=IMOVIE
      NGPAR=IPARAM

      IF (LMOVIE) THEN
         CALL WMOVIEDM (' ',JLEV,ZDUM,NGMOV,1)
      ELSE
        DO IFLD=1,NGPAR
          IOPROC=NASPIO(1,IFLD)
          IF (MYPROC.EQ.IOPROC) THEN
             CALL DIWRSPE(IOPROC,IFLD,1,KLEV(IFLD),
     &         NSPEC2G,ZSPECG(1,IFLD))
             CALL SPREORD(1,ZDATA,ZSPECG(1,IFLD),.FALSE.)
             CALL FACOND (IREP,NPPPSH,CLTYP(IFLD),KLEV(IFLD),
     &                 CLPARA(IFLD),ZDATA,.TRUE.,
     &                 CLNOMA(IFLD),ILNOMA(IFLD),
     &                 ZVALCO(1,IFLD),ILONGD(IFLD))
             IF (MYPROC.NE.1)
     &       CALL DICOMOUT(CLNOMA(IFLD),ILNOMA(IFLD),ZVALCO(1,IFLD),
     &                  ILONGD(IFLD),ILONGD(IFLD),IFLD)
          IF(LOUTPUT)
     &      WRITE(NULOUT,'(2X,A,A,I3.3,'' WRITTEN TO ARPEGE FILE '')')
     &      CLTYP(IFLD),CLPARA(IFLD),KLEV(IFLD)
          ENDIF
        ENDDO
      ENDIF

      IF (.NOT.LMOVIE) THEN
        JDIM=2+NDLON*(NDGLG+2)
        IF (MYPROC.EQ.1) THEN
          DO IFL=1,NGPAR
            IF (NASPIO(1,IFL).NE.1)
     &      CALL DICOMOUT(CLNOMA(IFL),ILNOMA(IFL),ZVALCO(1,IFL),
     &                    ILONGD(IFL),JDIM,IFL)
            CLLNOM=CLNOMA(IFL)
            ZZVALCO=0.
            ZZVALCO(1:ILONGD(IFL))=ZVALCO(1:ILONGD(IFL),IFL)
            CALL FAISAN (IREP,NPPPSH,CLLNOM(1:ILNOMA(IFL)),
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

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE WRPLPPADM
