      SUBROUTINE COVANOI

!**** *COVANOI*  - Emulate the operational O.I. analysis

!     Purpose.
!     --------
!           Kalman assimilation with pseudo-operational OI algorithm

!**   Interface.
!     ----------
!        *CALL* *COVANOI

!     Explicit arguments :
!     --------------------
!        None

!     Implicit arguments :
!     --------------------
!        input : observation file
!        input/output : VAZG model state, RCOVK covariance matrix

!     Method.
!     -------
!        1. prepare observation arrays and model state
!        Loop on each gridpoint parameter :
!        2. Select 24 nearby obs (8 max per quadrant)
!        3. Build their obs operator
!        4. compute corresponding line of gain matrix using
!           Pf parameterization (not RCOVK) and write it on disk
!        End of the loop
!        5. Update model state
!        6. Analysis of error covariances (I-KH)P(I-KH)+KRK using RCOVK

!     Externals.
!     ----------
!        COVPROB,COVOIOB,COVOPOB,COVOICO,COVOIGA,COVOIMO,COVOIER
!        USER_CLOCK

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 93-01-11 Francois Bouttier
!        Modified : 97-10-03 D Dent (replace SECOND with USER_CLOCK)
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDLON
      USE YOMLUN   , ONLY : NULOUT   ,NULUSR1  ,NULUSR2  ,NULUSR5
      USE YOMCVA   , ONLY : NVADIM   ,NOBPAC   ,VBZX     ,VKAH     ,
     &            VKAR     ,VKAZ
      USE YOMKAL   , ONLY : LVERBAN  ,LCPROB   ,LANOI
      USE YOMANCS  , ONLY : RDEGREES

      IMPLICIT LOGICAL(L)

      INTERFACE
#include "user_clock.h"
      END INTERFACE

      INTEGER IOBVNM(NOBPAC),IOBRA(NOBPAC)
      REAL ZOBLON(NOBPAC),ZOBLAT(NOBPAC)
      REAL ZOBOB(NOBPAC,NOBPAC),ZXOB(NOBPAC),ZINCREM(NDLON*NDGL)
!      NOBPAC(YOMCVA)=number of observations selected
!      ZOBLON(),ZOBLAT(),IOBVNM()=information on obs:lon,lat,vnm type
!      ZOBOB(),ZXOB=first-guess covs:(obs,obs) and (X,obs)
!      ZINCREM vector of increments in analysis space

!*    1. Initializations
!        ---------------

      LLWINC=.TRUE.
      LLBUF=.FALSE.
      IDIMANA=NDLON*NDGL
      ZTOIOB=0.
      ZTOIOP=0.
      ZTOPOB=0.
      ZTOICO=0.
      ZTOIGA=0.
      ZTOIER=0.
      WRITE(NULOUT,*) 'ANALYSIS OF MODEL STATE AND COVARIANCES :'
      CALL USER_CLOCK(PTOTAL_CP=ZTANOI)
      WRITE(NULOUT,*) 'PREPARATION OF THE OBSERVATIONS'
      CALL FLUSH(NULOUT)
      CALL COVPROB(IGOOFY)

      IF(LCPROB) THEN
        WRITE(NULOUT,*) 'PRECOMPUTATION ON DISK OF ALL OBS OPERATORS'
        OPEN(NULUSR1,FILE='LINH',FORM='UNFORMATTED',ACCESS='DIRECT',
     &        RECL=8*(NVADIM+2))
        CALL USER_CLOCK(PTOTAL_CP=ZTIM1)
        CALL FLUSH(NULOUT)
        CALL COVOIOP(NULUSR1)
        CALL USER_CLOCK(PTOTAL_CP=ZTIM2)
        ZTOIOP=ZTIM2-ZTIM1
      ENDIF

      WRITE(NULOUT,*) 'THE ANALYSIS IS CARRIED ON GDPT Z500'
      DO JINC=1,IDIMANA
        ZINCREM(JINC)=0.
      ENDDO

!*    2. Loop on gridpoints for obs selection
!        ------------------------------------

!      Workfile with NDLONxNDGL lines of the KH matrix(NVADIM cols)
      CLOSE(NULUSR2)
      OPEN(NULUSR2,FILE='LINKH',FORM='UNFORMATTED')
!      Workfile with NDLONxNDGL lines of the K(SR) matrix
!       (NOBPAC real coeffs, NOBPAC integer indices)
      CLOSE(NULUSR5)
      OPEN(NULUSR5,FILE='LINKSR',FORM='UNFORMATTED')

!      Main loop
      DO JAN=1,IDIMANA
        ILON=(JAN-1)/NDGL+1
        IGL=JAN-NDGL*(ILON-1)

        IF(LVERBAN.OR.(JAN.LT.20).OR.(MOD(JAN,50).EQ.0))
     &   WRITE(NULOUT,*) ' COVANOI : gridpoint ilon=',ILON,' igl=',IGL
!      Select the NOBPAC observations to use with their NCMFLG flag
        CALL USER_CLOCK(PTOTAL_CP=ZTIM1)
        CALL COVOIOB(ILON,IGL,IOBTODO,ZOBLON,ZOBLAT,IOBVNM,IOBRA)
        CALL USER_CLOCK(PTOTAL_CP=ZTIM2)
        ZTOIOB=ZTOIOB+ZTIM2-ZTIM1
        CALL FLUSH(NULOUT)
!      IOBTODO is the actual number of obs found

!*    3. Build the observation operator (+ z-Hx) for the point
!        -----------------------------------------------------

        IF(LANOI) WRITE(NULOUT,*) 'Building obs oper no.',JAN,
     &   ' obtodo=',IOBTODO
        CALL USER_CLOCK(PTOTAL_CP=ZTIM1)
        IF(LCPROB) THEN
          DO JO=1,NOBPAC
            IF(JO.LE.IOBTODO)THEN
              IF(LANOI)WRITE(NULOUT,*)' read no.',JO,' index=',
     &         IOBRA(JO),
     &         ' typ=',IOBVNM(JO)
              CALL FLUSH(NULOUT)
              READ(NULUSR1,REC=IOBRA(JO)) VBZX,ZVARO,ZINNO
              IF(LANOI)WRITE(NULOUT,*)' var=',ZVARO,' inno=',ZINNO
            ELSE
              DO JJ=1,NVADIM
                VBZX(JJ)=0.
              ENDDO
              ZVARO=0.
              ZINNO=0.
            ENDIF
            DO JJ=1,NVADIM
              VKAH(JO,JJ)=VBZX(JJ)
            ENDDO
            DO JJ=1,NOBPAC
              VKAR(JO,JJ)=0.
            ENDDO
            VKAR(JO,JO)=ZVARO
            VKAZ(JO)=ZINNO
          ENDDO
        ELSE
!       no obsoper are available on disk, compute them
          IF(.NOT.LANOI) LLBUF=LVERBAN
          IF(.NOT.LANOI) LVERBAN=.FALSE.
          CALL COVOPOB(JAN,1,1,IOBTODO)
          IF(.NOT.LANOI) LVERBAN=LLBUF
        ENDIF
        CALL USER_CLOCK(PTOTAL_CP=ZTIM2)
        ZTOPOB=ZTOPOB+ZTIM2-ZTIM1
        IF (LVERBAN) CALL FLUSH(NULOUT)

!*    4. Compute line of gain matrix, send it on disk
!        --------------------------------------------

!       Prepare computation using the parameterization of first-guess
!       errors on z,U,V: ZOBLON,ZOBLAT,IOBVNM -> ZOBOB,ZXOB
        IF(LANOI) THEN
          WRITE(NULOUT,*) 'Computing first-guess covariances...'
          WRITE(NULOUT,*)'args ILON=',ILON,' IGL=',IGL,' IOBTODO=',
     &     IOBTODO
          WRITE(NULOUT,*) 'dump ZOBLON   ZOBLAT  IOBVNM'
          DO JJ=1,IOBTODO
            WRITE(NULOUT,412) ZOBLON(JJ)*RDEGREES,ZOBLAT(JJ)*RDEGREES,
     &       IOBVNM(JJ)
          ENDDO
412       FORMAT(2F9.1,I8)
          WRITE(NULOUT,*) ' '
        ENDIF
        CALL USER_CLOCK(PTOTAL_CP=ZTIM1)
        CALL COVOICO(ILON,IGL,IOBTODO,ZOBLON,ZOBLAT,IOBVNM,ZOBOB,ZXOB)
        CALL USER_CLOCK(PTOTAL_CP=ZTIM2)
        ZTOICO=ZTOICO+ZTIM2-ZTIM1

        CALL COVOIGA(IOBTODO,ZOBOB,ZXOB,IOBRA,ZINC)
        CALL USER_CLOCK(PTOTAL_CP=ZTIM1)
        ZTOIGA=ZTOIGA+ZTIM1-ZTIM2
!      Accumulate the increments in ZINCREM
        ZINCREM(JAN)=ZINC

      ENDDO
      CLOSE(NULUSR1)
      CLOSE(NULUSR2)
      CLOSE(NULUSR5)

!*    5. Update model state
!        ------------------
      CALL COVOIMO(ZINCREM)

!*    6. Update error covariances using that gain matrix
!        -----------------------------------------------

      CALL USER_CLOCK(PTOTAL_CP=ZTIM2)
      CALL COVOIER
      CALL USER_CLOCK(PTOTAL_CP=ZTIM1)
      ZTOIER=ZTIM1-ZTIM2

      WRITE(NULOUT,*) 'CPU Time for the analysis :'
      CALL USER_CLOCK(PTOTAL_CP=ZTIM2)
      IF(LCPROB) WRITE(NULOUT,*) 'obs operwrit  :',ZTOIOP
      WRITE(NULOUT,*) 'obs selection :',ZTOIOB
      WRITE(NULOUT,*) 'obs operators :',ZTOPOB
      WRITE(NULOUT,*) '1st guess cov :',ZTOICO
      WRITE(NULOUT,*) 'gain matrix   :',ZTOIGA
      WRITE(NULOUT,*) 'P update      :',ZTOIER
      WRITE(NULOUT,*) 'Total         : ',ZTIM2-ZTANOI

      RETURN
      END SUBROUTINE COVANOI
