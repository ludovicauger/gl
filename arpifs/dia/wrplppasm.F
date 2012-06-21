      SUBROUTINE WRPLPPASM(CDCONF)

!**** *WRPLPP*  - WRITES OUT THE PRESSURE LEVEL POST-PROCESSED FIELDS

!     PURPOSE.
!     --------
!        CODE IN GRIB FORMAT AND WRITE OUT TO
!     AN ARPEGE FILE, THE PRESSURE LEVEL POST-PROCESSED FIELDS.

!**   INTERFACE.
!     ----------
!        *CALL* *WRPLPPASM(CDCONF)

!        EXPLICIT ARGUMENTS :     CDCONF - CONFIGURATION OF CALL
!        --------------------


!        IMPLICIT ARGUMENTS :      THE SPECTRAL ARRAY.
!        --------------------      the post-processed array(s)

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        WMOVIESM translates from spec to gd pt and writes out result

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
!        Modified : 98-02-13 J.P. Piedelievre - bug in indices
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT   ,NPPPSH
      USE YOMCT0   , ONLY : NCONF    ,LFDBOP   ,LRPOLE   ,LMDYPP   ,
     &            LMESSP
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDLON    ,NFLEV    ,
     &            NFPASS   ,NSEFRE   ,NSPEC2   ,NS3D     ,NS2D
      USE YOMLAP   , ONLY : NVALUE   ,NSPINDX  ,NSPINDXG ,RLAPIN
      USE YOMSP    , ONLY : SPAUX    ,SPVOR    ,SPDIV    ,SPT      ,
     &            SPQ      ,SPSV     ,SPSP
      USE YOMDYN   , ONLY : TSTEP
      USE YOMGRB   , ONLY : NGRBZ    ,NGRBT    ,NGRBQ    ,NGRBW    ,
     &            NGRBVO   ,NGRBD    ,NGRBR
      USE YOMOP    , ONLY : CFNPL    ,CNMCA    ,LINC
      USE YOMPPC   , ONLY : M3DSPP   ,MPLEV    ,NO3DSP   ,NOPLEV   ,
     &            LMSLP    ,LMOVIE
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMVAR   , ONLY : NSIM4D
      USE YOMGEM   , ONLY : NLOEN
      USE YOMPPDY  , ONLY : CILIPDY  ,NFPPYU   ,NCOMPDY  ,NDYLSTP  ,
     &            LWPDYPP  ,LWPDYDI
      USE YOMCST   , ONLY : RDAY

      IMPLICIT LOGICAL(L)
      CHARACTER*1 CDCONF
      CHARACTER*4 CLPREF
      CHARACTER CLFNSH*16,CLFLNAM*16
      REAL ZFPDAT(NSPEC2),ZFPDATI(NSEFRE)
      REAL ZSPTMP(NSPEC2)
      REAL ZREAL(NDLON*(NDGL+2))
      INTEGER IDATEF(11)
      CHARACTER CLPAS*16
      LOGICAL LLSCVA(NFPASS+1)
      INTEGER ILMO(12)
#include "fcttim.h"

!     ------------------------------------------------------------------

!*       1.    PREPARATIONS.
!              --------------

      IF (LMESSP) THEN
        CALL WRPLPPADM(CDCONF)
        RETURN
      ENDIF

!*       1.1   OPEN FILES.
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
      WRITE(UNIT=NULOUT,FMT='('' WRITE P-L. DATA ON FILE '',A16)')
     &   CLFNSH
      INBARP = NFLEV * NS3D + NS2D
      INIMES = 1
      INBARI = 0
      CALL FAITOU(IREP,NPPPSH,.TRUE.,CLFNSH,'UNKNOWN',.TRUE.,.TRUE.,
     &   INIMES,INBARP,INBARI,CNMCA)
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
 130  CONTINUE
      IORDER=0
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
          IF(M3DSPP(J).EQ.(300+JVAR))      LLSCVA(JVAR)=.TRUE.
        ENDDO
      ENDDO

!      -----------------------------------------------------------

!*       2.    WRITE SPECTRAL DATA ON PRESSURE LEVELS.
!              ---------------------------------------


!*       2.1   CODE AND WRITE OUT GEOPOTENTIAL.
      IF(LLGEOP) THEN
        IORDER=1
        DO JLEV=1,NOPLEV

          IF (LMOVIE) THEN
            DO JSP=1,NSPEC2
              ZFPDAT(JSP)=SPAUX(JLEV,JSP,1)
            ENDDO
            CALL WMOVIESM ('GEOPOTENTIAL',JLEV,ZFPDAT)
          ELSE
            DO JSP=1,NSEFRE
              ZFPDAT(JSP)=SPAUX(JLEV,NSPINDX(JSP),1)
            ENDDO
            CALL FAIENC(IREP,NPPPSH,'P',MPLEV(JLEV),
     &               'GEOPOTENTIEL',ZFPDAT,.TRUE.)
          ENDIF
        ENDDO
      ENDIF

!*       2.2   CODE AND WRITE OUT TEMPERATURE.
      IF(LLTEMP) THEN
        DO JLEV=1,NOPLEV
          IF (LMOVIE) THEN
            DO JSP=1,NSPEC2
              ZFPDAT(JSP)=SPT(JLEV,JSP)
            ENDDO
            CALL WMOVIESM ('TEMPERATURE',JLEV,ZFPDAT)
          ELSE

            DO JSP=1,NSEFRE
              ZFPDAT(JSP)=SPT(JLEV,NSPINDX(JSP))
            ENDDO
            CALL FAIENC(IREP,NPPPSH,'P',MPLEV(JLEV),
     &               'TEMPERATURE',ZFPDAT,.TRUE.)
          ENDIF
        ENDDO
      ENDIF

!*       2.3   CODE AND WRITE OUT SPECIFIC HUMIDITY.
      IF(LLSHUM) THEN
        DO JLEV=1,NOPLEV
          IF (LMOVIE) THEN
            DO JSP=1,NSPEC2
              ZFPDAT(JSP)=SPQ(JLEV,JSP)
            ENDDO
            CALL WMOVIESM ('SPECIFIC HUMIDITY',JLEV,ZFPDAT)
          ELSE

            DO JSP=1,NSEFRE
              ZFPDAT(JSP)=SPQ(JLEV,NSPINDX(JSP))
            ENDDO
            CALL FAIENC(IREP,NPPPSH,'P',MPLEV(JLEV),
     &               'HUMI_SPECIFIQUE',ZFPDAT,.TRUE.)
          ENDIF
        ENDDO
      ENDIF

!*       2.4   CODE AND WRITE OUT VERTICAL VELOCITY.
      IF(LLVWND) THEN
        IORDER=IORDER+1
        DO JLEV=1,NOPLEV
          IF (LMOVIE) THEN
            DO JSP=1,NSPEC2
              ZFPDAT(JSP)=SPAUX(JLEV,JSP,3)
            ENDDO
            CALL WMOVIESM ('VERTICAL VELOCITY',JLEV,ZFPDAT)
          ELSE

            DO JSP=1,NSEFRE
              ZFPDAT(JSP)=SPAUX(JLEV,NSPINDX(JSP),3)
            ENDDO
            CALL FAIENC(IREP,NPPPSH,'P',MPLEV(JLEV),
     &               'VITESSE_VERTICALE',ZFPDAT,.TRUE.)
          ENDIF
        ENDDO
      ENDIF

!*       2.5   CODE AND WRITE OUT VORTICITY.
      IF(LLVOR) THEN
        DO JLEV=1,NOPLEV
          DO JNM=1,NSPEC2
            ZSPTMP(JNM)=SPVOR(JLEV,JNM)*RLAPIN(NVALUE(JNM))
          ENDDO

          IF (LMOVIE) THEN
            CALL WMOVIESM('STREAM FUNCTION',JLEV,ZSPTMP)
          ELSE
            DO JSP=1,NSEFRE
              ZFPDAT(JSP)=ZSPTMP(NSPINDX(JSP))
            ENDDO
            CALL FAIENC(IREP,NPPPSH,'P',MPLEV(JLEV),
!    S             'VORTICITE',ZFPDAT,.TRUE.)
     &       'FONC.COURANT',ZFPDAT,.TRUE.)
          ENDIF
        ENDDO
      ENDIF

!*       2.6   CODE AND WRITE OUT DIVERGENCE.
      IF(LLDIV) THEN
        DO JLEV=1,NOPLEV
          DO JNM=1,NSPEC2
            ZSPTMP(JNM)=SPDIV(JLEV,JNM)*RLAPIN(NVALUE(JNM))
          ENDDO

          IF (LMOVIE) THEN
            CALL WMOVIESM('POT. VITESSE',JLEV,ZSPTMP)
          ELSE
            DO JSP=1,NSEFRE
              ZFPDAT(JSP)=ZSPTMP(NSPINDX(JSP))
            ENDDO
            CALL FAIENC(IREP,NPPPSH,'P',MPLEV(JLEV),
!    S                  'DIVERGENCE',ZFPDAT,.TRUE.)
     &                  'POT.VITESSE',ZFPDAT,.TRUE.)
          ENDIF
        ENDDO
      ENDIF

!*       2.7   CODE AND WRITE OUT RELATIVE HUMIDITY.
      IF(LLRHUM) THEN
        DO JLEV=1,NOPLEV
          IF (LMOVIE) THEN
            DO JSP=1,NSPEC2
              ZFPDAT(JSP)=SPAUX(JLEV,JSP,2)
            ENDDO
            CALL WMOVIESM ('RELATIVE HUMIDITY',JLEV,ZFPDAT)
          ELSE

            DO JSP=1,NSEFRE
              ZFPDAT(JSP)=SPAUX(JLEV,NSPINDX(JSP),2)
            ENDDO
            CALL FAIENC(IREP,NPPPSH,'P',MPLEV(JLEV),
     &               'HUMI_RELATIVE',ZFPDAT,.TRUE.)
          ENDIF
        ENDDO
      ENDIF

!*       2.8   CODE AND WRITE SEA PRESSURE.
      IF(LLMSLP) THEN
        IF (LMOVIE) THEN
          DO JSP=1,NSPEC2
            ZFPDAT(JSP)=SPSP(JSP)
          ENDDO
          CALL WMOVIESM ('SEA PRESSURE',-1,ZFPDAT)
        ELSE

          DO JSP=1,NSEFRE
            ZFPDAT(JSP)=SPSP(NSPINDX(JSP))
          ENDDO
          CALL FAIENC(IREP,NPPPSH,'MSL',1,
     &     'PRESSURE',ZFPDAT,.TRUE.)
        ENDIF
      ENDIF

!*       2.9   CODE AND WRITE OUT SCALAR VARIABLES.
      DO JVAR=1,NFPASS
        IF(LLSCVA(JVAR)) THEN
          WRITE(UNIT=CLPAS,FMT='(''SCALAIRE.'',I1)') JVAR
          DO JLEV=1,NOPLEV
            IF (LMOVIE) THEN
! NOT IMPLEMENTED
            ELSE

              DO JSP=1,NSEFRE
                ZFPDAT(JSP)=SPSV(JLEV,NSPINDX(JSP),JVAR)
              ENDDO
              CALL FAIENC(IREP,NPPPSH,'P',MPLEV(JLEV),
     &         CLPAS,ZFPDAT,.TRUE.)
            ENDIF
          ENDDO
        ENDIF
      ENDDO


!--------------------------------------------------------------------
!*    6.0- WRITE ON FILE MODERN DYN. MET. POST-PROCESSED FIELDS


!     some print out first
      IF ( LMDYPP .AND. LWPDYDI .AND. NCOMPDY.GT.0 ) THEN
        CALL PP2DIOD
      ENDIF

      IF ( LMDYPP .AND. LWPDYPP ) THEN

        IF ( NCOMPDY.EQ.0 ) THEN
          WRITE (NULOUT,*) ' '
          WRITE (NULOUT,*) ' WR-pp - 2D DYN. MET FIELDS : ',
     &     ' THEY SHOULD GO ON FILE BUT HAVE NOT BEEN COMPUTED '
          WRITE (NULOUT,*) ' '

        ELSE
          WRITE (NULOUT,*) ' '
          WRITE (NULOUT,*) ' WRpp - 2D DYN MET FIELDS TO BE WRITTEN'
          WRITE (NULOUT,*) ' COMPUTED AT TIME STEP ',NDYLSTP
          WRITE (NULOUT,*) ' CURRENT STEP : ',NSTEP
          WRITE (NULOUT,*) ' '

          IF (LMOVIE) THEN
! NOT IMPLEMENTED
          ELSEIF ( LFDBOP ) THEN
!  NOT IMPLEMENTED
          ELSE
            LLPOLE = LRPOLE .AND. NDGSA.LE.0
            IF ( LLPOLE ) THEN
              WRITE (NULOUT,*) ' POLES ARE WRITTEN '
              IDEB = 0
              IFIN = NDGL + 1
            ELSE
              WRITE (NULOUT,*) ' POLES ARE COMPUTED AND WRITTEN '
              IDEB = 1
              IFIN = NDGL
            ENDIF

            DO JFDY = 1, NFPPYU

              IF ( LLPOLE ) THEN
                INDEX = 0
              ELSE
                INDEX = NLOEN(1)
                ZXPDY1 = 0.
                ZXPDY2 = 0.
                DO JLON = 1, NLOEN(1)
                  ZXPDY1 = ZXPDY1 + XPPMDY(JLON,JFDY,1)/NLOEN(1)
                  ZXPDY2 = ZXPDY2 + XPPMDY(JLON,JFDY,NDGL)/NLOEN(1)
                ENDDO
              ENDIF

              DO JGL = IDEB, IFIN
                DO JLON = 1, NLOEN(JGL)
                  ZREAL(INDEX+JLON) = XPPMDY(JLON,JFDY,JGL)
                ENDDO
                INDEX = INDEX + NLOEN(JGL)
              ENDDO
              IF ( .NOT.LLPOLE ) THEN
                DO JLON = 1, NLOEN(1)
                  ZREAL(JLON) = ZXPDY1
                  ZREAL(INDEX+JLON) = ZXPDY2
                ENDDO
              ENDIF

              IFLD = NPDYRQ( JFDY )
              WRITE (NULOUT,*) ' WRITE FIELD ',JFDY,' : ',
     &         CILIPDY(IFLD)
              CALL FAIENC (IREP,NPPPSH,'DM2D',1,CILIPDY(IFLD),
     &         ZREAL,.FALSE.)

            ENDDO
          ENDIF
        ENDIF

      ENDIF


!     ------------------------------------------------------------------

!*       3.    CLOSE  FILES.
!              -------------

      IF (LMOVIE) THEN
! NOTHING TO DO
      ELSE
        IF (LRFILAF) THEN
          CALL LFILAF(IREP,NPPPSH,.FALSE.)
        ENDIF
        CALL FAIRME(IREP,NPPPSH,'UNKNOWN')
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE WRPLPPASM
