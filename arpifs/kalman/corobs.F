      SUBROUTINE COROBS(PDG)

!**** *COROBS*  - Correlation compositing on obs points

!     Purpose.
!     --------
!         Comparison of EKF correlations with obs error statistics

!**   Interface.
!     ----------
!        *CALL* *COROBS(PDG:input)

!     Explicit arguments :
!     --------------------
!          PDG(NDLON,NDGL,NDLON,NDGL) gdpt correlation matrix

!     Implicit arguments :
!     --------------------
!         None.

!     Method.
!     -------
!         0. Obs array initializations
!         1. Build correlation matrix in spectral space
!         2. Composit correlations versus distance between obs pairs
!         3. Display it

!     Externals.
!     ----------
!         COVRESP,LOCOBOP

!     Reference.
!     ----------
!        ECMWF research department documentation of the
!     "in core model"
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        F. Bouttier 93-07-22 *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 93-07-22 Francois Bouttier
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NDLSM    ,NSMAX    ,NSEFRE
      USE YOMLUN   , ONLY : NULOUT   ,NULUSR5
      USE YOMCVA   , ONLY : NVADIM   ,VBZX     ,RCOVK
      USE YOMKAL   , ONLY : LVERBAN
      USE YOMKAP   , ONLY : NPARLOC
      USE YOMLAP   , ONLY : NASN0    ,RLAPDI
      USE YOMCST   , ONLY : RPI      ,RA
      USE SUB_SCAAS

      IMPLICIT LOGICAL(L)
      PARAMETER(JPDIST=70)
      REAL ZBUF(NVADIM)
      REAL ZTRA(0:NDLSM,1,NDGSA:NDGEN),ZGDPT(NDLON,NDGL)
      REAL ZCOR(0:JPDIST,5)
      INTEGER ITOTAL(0:JPDIST)

!*    0. Initializations of obs array

      WRITE(NULOUT,*) '------------------------------------------'
      WRITE(NULOUT,*) ' INITIALIZATION OF OBS ARRAYS FOR ',
     &    ' CORRELATION COMPOSITS ON OBS POINTS :'
      CALL COVPROB(IGOOFY)

!*    1. Send the gdpt correlation matrix into spectral vort space
!        ---------------------------------------------------------

      WRITE(NULOUT,*) 'Building spectral correlation matrix...'

!       1.1 Save RCOVK

      CLOSE(NULUSR5)
      OPEN(NULUSR5,FORM='UNFORMATTED')
      WRITE(NULUSR5) RCOVK

!       1.2 Into spectral space

      CALL COVRESP(PDG)

!       1.3 Into vorticity

      DO JN=0,NSMAX
        DO JM=-JN,JN
          DO JJ=1,NSEFRE
            RCOVK(JJ,NASN0(JN)+JM)=RCOVK(JJ,NASN0(JN)+JM)*RLAPDI(JN)
            RCOVK(NASN0(JN)+JM,JJ)=RCOVK(NASN0(JN)+JM,JJ)*RLAPDI(JN)
          ENDDO
        ENDDO
      ENDDO

!       2. Composit correlations - just like CORGLOB

!     We build an histogram with even diameter=distance step
      WRITE(NULOUT,*) 'COMPOSIT OF CORREL AGAINST RADIUS'

!         2.1 Initializations

      DO JR=0,JPDIST
        ZCOR(JR,1)=0.
        ZCOR(JR,2)=1.E99
        ZCOR(JR,3)=-1.E99
        ITOTAL(JR)=0
      ENDDO

!         2.2 Loop on observation pairs

      ZMATT=0.
      DO JJ=1,NPARLOC
        CALL LOCOBOP(JJ,LVERBAN,JJ,.TRUE.,ZLA1,ZLO1)
        CALL MXVA(RCOVK,1,NVADIM,VBZX,1,ZBUF,1,NVADIM,NVADIM)
!     Compute correction for spectral attenuation in ZMATT
        CALL SCAAS(NVADIM,VBZX,ZBUF,ZVAR)
        IF(ZVAR.LT.0.) CALL ABOR1('RCOVK IS NON POSITIVE !')
        ZMATT=ZMATT+ZVAR
        DO JK=1,JJ
          CALL LOCOBOP(JK,LVERBAN,JK,.TRUE.,ZLA2,ZLO2)
          CALL SCAAS(NVADIM,VBZX,ZBUF,ZCOR12)

!         2.3 Composit of coefficients against distance r

!     distance on the real untransformed sphere like in COVANG
          ZSLA=ZLA1+ZLA2
          ZDLA=ZLA1-ZLA2
          ZDLO=ZLO1-ZLO2
          ZCOSA=.5*(COS(ZDLA)*(COS(ZDLO)+1)+COS(ZSLA)*(COS(ZDLO)-1))
          ZCOSA=MIN(MAX(-1.,ZCOSA),1.)
          ZDIS=RA*ACOS(ZCOSA)
!     class identification and updating
          IR=INT(ZDIS/(RA*RPI)*JPDIST+.5)
          IF ((IR.LT.0).OR.(IR.GT.JPDIST)) THEN
            WRITE(NULOUT,*)'**ERROR IN DISTANCE CALCULATION:DIST=',ZDIS
            CALL ABOR1('ERROR IN COROBS, LOOP 222')
          ENDIF
          ZCOR(IR,1)=ZCOR(IR,1)+ZCOR12
          IF (ZCOR12.LT.ZCOR(IR,2)) ZCOR(IR,2)=ZCOR12
          IF (ZCOR12.GT.ZCOR(IR,3)) ZCOR(IR,3)=ZCOR12
          ITOTAL(IR)=ITOTAL(IR)+1

!       2.4 End of the loops

        ENDDO
      ENDDO
      ZMATT=ZMATT/REAL(NPARLOC)
      WRITE(NULOUT,*) 'MEAN SPECTRAL CORREL ATTENUATION = ',ZMATT

!*       3. Print the correlation composit

      WRITE(NULOUT,*)
     &  ' DISTANCE      MEAN           MIN           MAX         POP'
      DO JR=0,JPDIST
        IF (ITOTAL(JR).GT.0) THEN
          ZMEAN=ZCOR(JR,1)/(REAL(ITOTAL(JR))*ZMATT)
          ZMIN=ZCOR(JR,2)/ZMATT
          ZMAX=ZCOR(JR,3)/ZMATT
        ELSE
          ZMEAN=0.
          ZMIN=0.
          ZMAX=0.
        ENDIF
        ZDEC=REAL(JR)/REAL(JPDIST)*RA*RPI
        WRITE(NULOUT,312) ZDEC,ZMEAN,ZMIN,ZMAX,ITOTAL(JR)
      ENDDO
312   FORMAT(1X,F11.1,3(1X,F11.7),1X,I11)

!       5. The End

!        Rcover RCOVK
      REWIND(NULUSR5)
      READ(NULUSR5) RCOVK
      CLOSE(NULUSR5)

      WRITE(NULOUT,*) 'SUBROUTINE COROBS COMPLETED.'
      RETURN
      END SUBROUTINE COROBS

