      SUBROUTINE ESPNORMDM(KINDPP)

!**** *ESPNORMDM* - Compute norms in spectral space for DM version

!     Purpose.
!     --------
!        Compute the norm in spectral space for all levels and
!        variables.

!**   Interface.
!     ----------
!        *CALL* *SPNORMDM(KINDPP)

!        Explicit arguments :
!        --------------------

!        KINDPP        0 IF INTEGRATION, 1 IF POST-PROCESSING.    (INPUT

!        Implicit arguments :  The spectral arrays of the model.
!        --------------------

!     Method.
!     -------

!     Externals. None
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group  *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-09-20
!        MPP group : Development based on the ECMWF routines SPNORDM
!                    Adaptation for ALADIN.
!        Modified : 98-11-21 R. El Khatib set BACK NCPLM, NPME as global adresses
!                   98-07_10 J. Boutahar Phasing with cy19 of arpege IFS
!     ------------------------------------------------------------------

      USE YOMMP    , ONLY : MYSETB   ,NPTRLL   ,NPSP     ,MYPROC
      USE YOMMPAUX , ONLY : TIMCOM
      USE YOMTAG   , ONLY : MTAGSPNO
      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFTHER   ,NFPASS   ,
     &            NFAUX    ,NFD2D    ,NFPP3M   ,NMSMAX   ,NSMAX    ,
     &            NSPEC2   ,NUMP
      USE YOMSP    , ONLY : SPAUX    ,SPVOR    ,SPDIV    ,SPHV     ,
     &            SPT      ,SPQ      ,SPSV     ,SPSP
      USE YEMSP    , ONLY : SPUB     ,SPVB
      USE YOMLAP   , ONLY : MYMS
      USE YEMLAP   , ONLY : RLEPDIM  ,RLEPINM  ,NESM0    ,NPME
      USE YOMCT0   , ONLY : NSPPR    ,NPROC
      USE YOMLUN   , ONLY : NULOUT
      USE YOMPPC   , ONLY : NOPLEV
      USE YOMSPNRM , ONLY : AVNRMSP  ,AVNRMVOR ,AVNRMDIV ,AVNRMT   ,
     &            AVNRMQ   ,AVNRMKE

      IMPLICIT LOGICAL (L)

      REAL ZTHERA(0:NFTHER),ZPASSA(0:NFPASS),
     &   ZAUXA(0:NFPP3M),ZTHERADER(0:NFTHER)
      REAL ZVNORM(0:NMSMAX,NFLEVG),
     &                 ZDNORM(0:NMSMAX,NFLEVG),
     &                 ZENORM(0:NMSMAX,NFLEVG),
     &                 ZPNORM(0:NMSMAX),
     &                 ZPNORMDER(0:NMSMAX),
     &                 ZTHERN(0:NMSMAX,NFLEVG,0:NFTHER),
     &                 ZTHERNDER(0:NMSMAX,NFLEVG,0:NFTHER),
     &                 ZPASSN(0:NMSMAX,NFLEVG,0:NFPASS),
     &                 ZAUXN(0:NMSMAX,NFLEVG,0:NFPP3M)
      REAL ZTRAV1(0:NMSMAX),ZTRAV2(0:NMSMAX),
     &                 ZTRAVA(NSPEC2)

      REAL ZXVKE(0:NMSMAX,NFLEVG)
      REAL ZXSP(0:NMSMAX)
      REAL ZXVOR(0:NMSMAX,NFLEVG), ZXDIV(0:NMSMAX,NFLEVG)
      REAL ZXT(0:NMSMAX,NFLEVG), ZXQ(0:NMSMAX,NFLEVG)
      REAL ZYVKE(0:NMSMAX,NFLEVG)
      REAL ZYSP(0:NMSMAX)
      REAL ZYVOR(0:NMSMAX,NFLEVG), ZYDIV(0:NMSMAX,NFLEVG)
      REAL ZYT(0:NMSMAX,NFLEVG),ZYQ(0:NMSMAX,NFLEVG)
      INTEGER ISMAX(0:NSMAX),ISNAX(0:NMSMAX)

      INTERFACE
#include "user_clock.h"
      END INTERFACE

      ZTHERA(0)=-.9999999
      ZTHERADER(0)=-.9999999
      ZPASSA(0)=-.9999999
      ZAUXA(0) =-.9999999
      ZUSLEVXG=0.

      LLPRTAV=NSPPR.GE.0
      LLPRTLV=NSPPR.GE.1
      LLPRTAL=NSPPR.GE.2

      CALL ELLIPS(NSMAX,NMSMAX,ISNAX,ISMAX)

      IF (KINDPP.EQ.0) THEN
        ILEVXG=NFLEVG
        ILEVXL=NFLEVL
        ZUSLEVXG=1./REAL(NFLEVG)
        ILEV1 = NPTRLL(MYSETB)
        ILEV2 = NPTRLL(MYSETB) + ILEVXL - 1
      ELSEIF (KINDPP.EQ.1) THEN
        IF (NOPLEV.EQ.0) THEN
          CALL ABOR1('ERROR IN ROUTINE SPNORM: NOPLEV=0')
        ELSE

!    still to be seen what to do to in this case
!    -------------------------------------------
          ILEVXG=MIN(NFLEVG,NOPLEV)
          ILEVXL=NFLEVL
          ILEV1 = NPTRLL(MYSETB)
          ILEV2 = NPTRLL(MYSETB) + ILEVXL - 1
          ZUSLEVXG=1./REAL(ILEVXG)
        ENDIF
      ENDIF

      DO JLEV=1,NFLEVG
        DO JMLOC=1,NUMP
          IM = MYMS(JMLOC)
          ZTHERN(IM,JLEV,0)=-.9999999
          ZTHERNDER(IM,JLEV,0)=-.9999999
          ZPASSN(IM,JLEV,0)=-.9999999
          ZAUXN(IM,JLEV,0) =-.9999999
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*       1.    COMPUTE NORMS IN SPECTRAL SPACE.
!              --------------------------------
!  In the distributed memory case, each node achieved a computation on KMLOC
!  So we compute the sum of SPXXX element for a km given (from 1 to IKN+1).

!*    1.1   VORTICITY AND DIVERGENCE.

      DO JLEV=ILEV1,ILEV2
        ILEVL=JLEV-ILEV1+1
        DO JMLOC=1,NUMP
          IM = MYMS(JMLOC)
          ZVNORM(IM,JLEV)=0.0
          ZDNORM(IM,JLEV)=0.0
          IKN = ISNAX(IM)
          DO JN=1,IKN+1
            ISP=NESM0(IM)+(JN-1)*4
            ZVNORM(IM,JLEV) = ZVNORM(IM,JLEV) + 
     &       (SPVOR(ILEVL,ISP)**2+SPVOR(ILEVL,ISP+1)**2+
     &       SPVOR(ILEVL,ISP+2)**2+SPVOR(ILEVL,ISP+3)**2)
            ZDNORM(IM,JLEV) = ZDNORM(IM,JLEV) + 
     &       (SPDIV(ILEVL,ISP)**2+SPDIV(ILEVL,ISP+1)**2+
     &       SPDIV(ILEVL,ISP+2)**2+SPDIV(ILEVL,ISP+3)**2)
          ENDDO
        ENDDO
      ENDDO


!*       1.2   THERMODYNAMIC VARIABLES.

      DO JVAR=1,NFTHER
        DO JLEV=ILEV1,ILEV2
          ILEVL=JLEV-ILEV1+1
          DO JMLOC=1,NUMP
            IM = MYMS(JMLOC)
            IKN = ISNAX(IM)
            ZTHERN(IM,JLEV,JVAR)=0.0
            DO JN=1,IKN+1
              ISP=NESM0(IM)+(JN-1)*4
              ZTHERN(IM,JLEV,JVAR)=ZTHERN(IM,JLEV,JVAR) + 
     &         (SPHV(ILEVL,ISP,JVAR)**2+SPHV(ILEVL,ISP+1,JVAR)**2+
     &         SPHV(ILEVL,ISP+2,JVAR)**2+SPHV(ILEVL,ISP+3,JVAR)**2)
            ENDDO
          ENDDO
        ENDDO
      ENDDO

      IF (LLPRTAL) THEN
        DO JVAR=1,NFTHER
          DO JLEV=ILEV1,ILEV2
            ILEVL=JLEV-ILEV1+1
            DO JMLOC=1,NUMP
              IM = MYMS(JMLOC)
              IKN = ISNAX(IM)
              ZTHERNDER(IM,JLEV,JVAR)=0.0
              DO JN=1,IKN+1
                ISP=NESM0(IM)+(JN-1)*4
                ISPE=NPME(IM)+(JN-1)
                ZTHERNDER(IM,JLEV,JVAR)=ZTHERNDER(IM,JLEV,JVAR)
     &           -RLEPDIM(ISPE)*
     &           (SPHV(ILEVL,ISP,JVAR)**2+SPHV(ILEVL,ISP+1,JVAR)**2+
     &           SPHV(ILEVL,ISP+2,JVAR)**2+SPHV(ILEVL,ISP+3,JVAR)**2)
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDIF !LLPRTAL

!*       1.3   PASSIV SCALAR VARIABLES.

      DO JVAR=1,NFPASS
        DO JLEV=ILEV1,ILEV2
          ILEVL=JLEV-ILEV1+1
          DO JMLOC=1,NUMP
            IM = MYMS(JMLOC)
            IKN = ISNAX(IM)
            ZPASSN(IM,JLEV,JVAR)=0.0
            DO JN=1,IKN+1
              ISP=NESM0(IM)+(JN-1)*4
              ZPASSN(IM,JLEV,JVAR)=ZPASSN(IM,JLEV,JVAR) + 
     &         (SPSV(ILEVL,ISP,JVAR)**2+SPSV(ILEVL,ISP+1,JVAR)**2+
     &         SPSV(ILEVL,ISP+2,JVAR)**2+SPSV(ILEVL,ISP+3,JVAR)**2)
            ENDDO
          ENDDO
        ENDDO
      ENDDO

!*       1.4   SURFACE PRESSURE IF KINDPP=0
!                  MSL PRESSURE IF KINDPP=1

      IF (NPSP.EQ.1.AND.NFD2D.GE.0) THEN
        DO JMLOC=1,NUMP
          IM = MYMS(JMLOC)
          IKN = ISNAX(IM)
          ZPNORM(IM)=0.0
          DO JN=1,IKN+1
            ISP=NESM0(IM)+(JN-1)*4
            ZPNORM(IM)=ZPNORM(IM) + 
     &       (SPSP(ISP)**2+SPSP(ISP+1)**2+
     &       SPSP(ISP+2)**2+SPSP(ISP+3)**2)
          ENDDO
        ENDDO

        IF (LLPRTAL) THEN
          DO JMLOC=1,NUMP
            IM = MYMS(JMLOC)
            IKN = ISNAX(IM)
            ZPNORMDER(IM)=0.0
            DO JN=1,IKN+1
              ISP=NESM0(IM)+(JN-1)*4
              ISPE=NPME(IM)+(JN-1)
              ZPNORMDER(IM)=ZPNORMDER(IM) -RLEPDIM(ISPE)*
     &        (SPSP(ISP)**2+SPSP(ISP+1)**2+
     &        SPSP(ISP+2)**2+SPSP(ISP+3)**2)
            ENDDO
          ENDDO
        ENDIF ! LLPRTAL
      ENDIF

!*       1.5   AUXILLARY VARIABLES.

      IFAUX1 = MIN((1-KINDPP)*NFAUX+KINDPP*NFPP3M,NFPP3M)
      IF (ALLOCATED(SPAUX)) THEN
        DO JVAR=1,IFAUX1
          DO JLEV=ILEV1,ILEV2
            ILEVL=JLEV-ILEV1+1
            DO JMLOC=1,NUMP
              IM = MYMS(JMLOC)
              IKN = ISNAX(IM)
              ZAUXN(IM,JLEV,JVAR)=0.0
              DO JN=1,IKN+1
                ISP=NESM0(IM)+(JN-1)*4
                ZAUXN(IM,JLEV,JVAR)=ZAUXN(IM,JLEV,JVAR) + 
     &           (SPAUX(ILEVL,ISP,JVAR)**2+SPAUX(ILEVL,ISP+1,JVAR)
     &           **2+SPAUX(ILEVL,ISP+2,JVAR)**2+
     &           SPAUX(ILEVL,ISP+3,JVAR)**2)
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDIF

!*       1.6      KINETIC ENERGY

      DO JLEV=ILEV1,ILEV2
        ILEVL=JLEV-ILEV1+1
        DO JMLOC=1,NUMP
          IM=MYMS(JMLOC)
          IKN = ISNAX(IM)
          ZENORM(IM,JLEV)=0.0
          DO JN=1,IKN+1
            ISP=NESM0(IM)+(JN-1)*4
            ISPE=NPME(IM)+(JN-1)
            ZENORM(IM,JLEV)=ZENORM(IM,JLEV) -RLEPINM(ISPE)*(
     &       SPVOR(ILEVL,ISP)**2+SPDIV(ILEVL,ISP)**2+
     &       SPVOR(ILEVL,ISP+1)**2+SPDIV(ILEVL,ISP+1)**2+
     &       SPVOR(ILEVL,ISP+2)**2+SPDIV(ILEVL,ISP+2)**2+
     &       SPVOR(ILEVL,ISP+3)**2+SPDIV(ILEVL,ISP+3)**2)
          ENDDO
        ENDDO
      ENDDO

!              -----------------------------------------------

!*     COLLECT CALCULATED SUMS OVER N

      MTAGSPNO = MTAGSPNO+1
      ITAG=MTAGSPNO
      CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK)
!!    TIMCOM(1) = TIMCOM(1) + ZCLOCK
      IF (NPROC.GT.1)
     &  CALL ECOLLMS(ZVNORM,ZDNORM,ZENORM,ZPNORM,ZTHERN,ZPASSN,ZAUXN,
     &               ZPNORMDER,ZTHERNDER,ITAG,ILEVXG,IFAUX1)
      CALL USER_CLOCK(PELAPSED_TIME_SINCE=ZCLOCK)
      TIMCOM(1) = TIMCOM(1) + ZCLOCK

      IF (MYPROC.EQ.1) THEN
        DO JLEV = 1,ILEVXG
          ZVNORM(0,JLEV) = SSUM(NMSMAX+1,ZVNORM(0,JLEV),1)
          ZDNORM(0,JLEV) = SSUM(NMSMAX+1,ZDNORM(0,JLEV),1)
          ZENORM(0,JLEV) = SSUM(NMSMAX+1,ZENORM(0,JLEV),1)
          ZENORM(0,JLEV) = (ZENORM(0,JLEV)+
     &        SPUB(JLEV)*SPUB(JLEV)+SPVB(JLEV)*SPVB(JLEV))*0.5
          ZVNORM(0,JLEV) = SQRT(ZVNORM(0,JLEV))
          ZDNORM(0,JLEV) = SQRT(ZDNORM(0,JLEV))
          DO JVAR=1,NFTHER
            ZTHERN(0,JLEV,JVAR) = SSUM(NMSMAX+1,ZTHERN(0,JLEV,JVAR),1)
            ZTHERN(0,JLEV,JVAR) = SQRT(ZTHERN(0,JLEV,JVAR))
          ENDDO
          DO JVAR=1,NFPASS
            ZPASSN(0,JLEV,JVAR) = SSUM(NMSMAX+1,ZPASSN(0,JLEV,JVAR),1)
            ZPASSN(0,JLEV,JVAR) = SQRT(ZPASSN(0,JLEV,JVAR))
          ENDDO
          IF (ALLOCATED(SPAUX)) THEN
            DO JVAR=1,IFAUX1
              ZAUXN(0,JLEV,JVAR) = SSUM(NMSMAX+1,ZAUXN(0,JLEV,JVAR),1)
              ZAUXN(0,JLEV,JVAR) = SQRT(ZAUXN(0,JLEV,JVAR))
            ENDDO
          ENDIF
        ENDDO
        IF (LLPRTAL) THEN
          DO JLEV = 1,ILEVXG
            DO JVAR=1,NFTHER
              ZTHERNDER(0,JLEV,JVAR) = SSUM(NMSMAX+1,
     &         ZTHERNDER(0,JLEV,JVAR),1)
              ZTHERNDER(0,JLEV,JVAR) = SQRT(ZTHERNDER(0,JLEV,JVAR))
            ENDDO
          ENDDO
          ZPNORMDER(0) = SSUM(NMSMAX+1,ZPNORMDER(0),1)
          ZPNORMDER(0) = SQRT(ZPNORMDER(0))
        ENDIF
        ZPNORM(0) = SSUM(NMSMAX+1,ZPNORM(0),1)
        ZPNORM(0) = SQRT(ZPNORM(0))
        ZVNORA = SSUM(ILEVXG,ZVNORM(0,1),NMSMAX+1)*ZUSLEVXG
        ZDNORA = SSUM(ILEVXG,ZDNORM(0,1),NMSMAX+1)*ZUSLEVXG
        ZENORA = SSUM(ILEVXG,ZENORM(0,1),NMSMAX+1)*ZUSLEVXG
        DO JVAR=1,NFTHER
          ZTHERA(JVAR)=SSUM(ILEVXG,ZTHERN(0,1,JVAR),NMSMAX+1)*ZUSLEVXG
        ENDDO
        IF (LLPRTAL) THEN
          DO JVAR=1,NFTHER
            ZTHERADER(JVAR)=SSUM(ILEVXG,ZTHERNDER(0,1,JVAR),NMSMAX+1)
     &       *ZUSLEVXG
          ENDDO
        ENDIF
        DO JVAR=1,NFPASS
          ZPASSA(JVAR)=SSUM(ILEVXG,ZPASSN(0,1,JVAR),NMSMAX+1)*ZUSLEVXG
        ENDDO
        IF (ALLOCATED(SPAUX)) THEN
          DO JVAR=1,IFAUX1
            ZAUXA(JVAR)=SSUM(ILEVXG,ZAUXN(0,1,JVAR),NMSMAX+1)*ZUSLEVXG
          ENDDO
        ENDIF

!     ------------------------------------------------------------------

!*       1.7   PRINTS.

        IUL=NULOUT
        IF(LLPRTLV) THEN
          WRITE(IUL,*)' *** ALADIN NORMS - ', 'KINDPP=',KINDPP,'***'
          IF(KINDPP.EQ.0)THEN
            WRITE(IUL,'(A)') ' *** (0,0) IN SPECTRAL SPACE ***'
            WRITE(IUL,'(1X,A,1X,E21.15)') ' SURFACE PRESSURE ',
     &                                        SPSP(1)
            IF(NFTHER.GE.2)THEN
              WRITE(IUL,'(6(1X,A))') 'LEV'
     &         ,'   TEMPERATURE       '
     &         ,'    HUMIDITY         '
              DO JLEV=1,ILEVXG
                WRITE(IUL,'(1X,I3,2(1X,E21.15))')JLEV
     &           ,SPT(JLEV,1),SPQ(JLEV,1)
              ENDDO
            ELSEIF(NFTHER.EQ.1)THEN
              WRITE(IUL,'(6(1X,A))') 'LEV'
     &         ,'   TEMPERATURE       '
              DO JLEV=1,ILEVXG
                WRITE(IUL,'(1X,I3,1X,E21.15)')JLEV
     &           ,SPT(JLEV,1)
              ENDDO
            ENDIF
          ENDIF
        ENDIF

        IF(LLPRTAV) THEN
          WRITE(IUL,'(A)') ' *** NORMS IN SPECTRAL SPACE ***'
          IF (KINDPP.EQ.1) THEN
            WRITE(IUL,'(1X,A,1X,E21.15)') '     MSL PRESSURE ',ZPNORM(0)
          ELSEIF (KINDPP.EQ.0) THEN
            WRITE(IUL,'(1X,A,1X,E21.15)') ' SURFACE PRESSURE ',ZPNORM(0)
          ENDIF
          IF(NFTHER.GE.2) THEN
            WRITE(IUL,'(6(1X,A))') 'LEV','    VORTICITY        '
     &       ,'    DIVERGENCE       '
     &       ,'   TEMPERATURE       '
     &       ,'    HUMIDITY         '
     &       ,'   KINETIC ENERGY    '
            I1=MIN(1,NFTHER)
            I2=MIN(2,NFTHER)
            WRITE(IUL,'(1X,A,5(1X,E21.15))') 'AVE',ZVNORA,ZDNORA
     &       ,ZTHERA(I1),ZTHERA(I2),ZENORA
          ELSE
            WRITE(IUL,'(5(1X,A))') 'LEV','    VORTICITY        '
     &       ,'    DIVERGENCE       '
     &       ,'   TEMPERATURE       '
     &       ,'   KINETIC ENERGY    '
            I1=MIN(1,NFTHER)
            WRITE(IUL,'(1X,A,4(1X,E21.15))') 'AVE',ZVNORA,ZDNORA
     &       ,ZTHERA(I1),ZENORA
          ENDIF
        ENDIF
        AVNRMSP =ZPNORM(0)
        AVNRMVOR=ZVNORA
        AVNRMDIV=ZDNORA
        I1=MIN(1,NFTHER)
        I2=MIN(2,NFTHER)
        AVNRMT  =ZTHERA(I1)
        AVNRMQ  =ZTHERA(I2)
        AVNRMKE =ZENORA
        IF (LLPRTLV) THEN
          WRITE(IUL,*) ' *** NORMS on every level - ',
     &     'KINDPP=',KINDPP,' ***'
          DO JLEV=1,ILEVXG
            WRITE(IUL,'(1X,I3,5(1X,E21.15))')JLEV,ZVNORM(0,JLEV)
     &            ,ZDNORM(0,JLEV)
     &            ,ZTHERN(0,JLEV,I1),ZTHERN(0,JLEV,I2),ZENORM(0,JLEV)
          ENDDO
        ENDIF
        IF (KINDPP.EQ.1) THEN
          WRITE(IUL,'(4(1X,A))') 'LEV','  GEOPOTENTIEL       '
     &     ,'  HUMI.RELATIVE      '
     &     ,'  VITESSE VERT.      '
          I1=MIN(1,NFPP3M)
          I2=MIN(2,NFPP3M)
          I3=MIN(3,NFPP3M)
          IF (ALLOCATED(SPAUX)) THEN
            WRITE(IUL,'(1X,A,3(1X,E21.15))')
     &       'AVE',ZAUXA(I1),ZAUXA(I2),ZAUXA(I3)
            IF (LLPRTLV) THEN
              DO JLEV=1,ILEVXG
                WRITE(IUL,'(1X,I3,3(1X,E21.15))')
     &           JLEV,ZAUXN(0,JLEV,I1),ZAUXN(0,JLEV,I2)
     &           ,ZAUXN(0,JLEV,I3)
              ENDDO
            ENDIF
          ENDIF
        ELSEIF (KINDPP.EQ.0) THEN
          IF (ALLOCATED(SPAUX)) THEN
            WRITE(IUL,'(4(1X,A))') 'LEV','  VAR. AUX.          '
            I1=MIN(1,NFAUX)
            WRITE(IUL,'(1X,A, (1X,E21.15))') 'AVE',ZAUXA(I1)
            IF (LLPRTLV) THEN
              DO JLEV=1,ILEVXG
                WRITE(IUL,'(1X,I3, (1X,E21.15))')
     &           JLEV,ZAUXN(0,JLEV,I1)
              ENDDO
            ENDIF
          ENDIF
        ENDIF

        IF (NFPASS.NE.0) THEN
          WRITE(IUL,'(1X,A,5(1X,A,I2,A))') 'LEV'
     &     ,('    V. SCALAIRE',JJ,'    ',JJ=1,NFPASS)
          WRITE(IUL,'(1X,A,5(1X,E21.15))') 'AVE'
     &     ,(ZPASSA(JJ),JJ=1,NFPASS)
          IF (LLPRTLV) THEN
            DO JLEV=1,ILEVXG
              WRITE(IUL,'(1X,I3,5(1X,E21.15))')JLEV
     &         ,(ZPASSN(0,JLEV,JJ),JJ=1,NFPASS)
            ENDDO
          ENDIF
        ENDIF
!     ------------------------------------------------------------------

!*       6.    COMPUTE NORMS OF DERIVATIVES IN SPECTRAL SPACE.
!              -----------------------------------------------

        IF(LLPRTAL) THEN

          I1=MIN(1,NFTHER)
          I2=MIN(2,NFTHER)

          WRITE(IUL,'(A)')
     &     ' *** NORMS OF DERIVATIVES IN SPECTRAL SPACE ***'
          IF (KINDPP.EQ.0) THEN
            WRITE(IUL,'(4(1X,A))') 'LEV','    TEMPERATURE     '
     &                          ,'     HUMIDITY       '
     &                          ,' SURFACE PRESSURE   '
          ELSEIF (KINDPP.EQ.1) THEN
            WRITE(IUL,'(4(1X,A))') 'LEV','    TEMPERATURE     '
     &                          ,'     HUMIDITY       '
     &                          ,'     MSL PRESSURE   '
          ENDIF
          WRITE(IUL,'(1X,A,3(1X,E21.15))') 'AVE',ZTHERADER(I1)
     &     ,ZTHERADER(I2),ZPNORMDER(0)
          DO JLEV=1,ILEVXG
            WRITE(IUL,'(1X,I3,2(1X,E21.15))')JLEV,ZTHERNDER(0,JLEV,I1)
     &       ,ZTHERNDER(0,JLEV,I2)
          ENDDO
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ESPNORMDM
