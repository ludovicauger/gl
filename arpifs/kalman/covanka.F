      SUBROUTINE COVANKA

!**** *COVANKA*  - Kalman analysis master routine

!     Purpose.
!     --------
!           Assimilation with the Kalman Filter

!**   Interface.
!     ----------
!        *CALL* *COVANKA

!     Explicit arguments :
!     --------------------
!        None

!     Implicit arguments :
!     --------------------
!        input : observation file
!        input/output : VAZG model state, RCOVK covariance matrix

!     Method.
!     -------
!     1. prepare observation arrays and paquets
!     2  for each observation paquet :
!       3. build observation operator in control variable space
!       4. compute weights (gain matrix)
!       5. analysis of the covariances
!       6. analysis of the model state

!     Externals.
!     ----------
!        COVPROB,COVOPOB,COVGAIN,COVANCO,COVANMO

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 92-11-25 Francois Bouttier
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NDLSM
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCVA   , ONLY : NVADIM
      USE YOMKAL   , ONLY : LVERBAN

      IMPLICIT LOGICAL(L)
      INTEGER INPAC,INOBS
      LOGICAL LLPRT
      REAL ZTRA(0:NDLSM,1,NDGSA:NDGEN),ZGDPT(NDLON,NDGL),ZPHI(NVADIM)
!      INPAC=number of packets to process
!      NOBPAC in YOMCVA=max number of observations per paquet
!      VKAZ(NOBPAC)=innovation=increments obs-model
!      VKAR(NOBPAC,NOBPAC) in YOMCVA=their obs error covariances
!      VKAH(NOBPAC,NVADIM) in YOMCVA=the obs operator

!*    1. Initializations
!        ---------------

      WRITE(NULOUT,*) '   ANALYSIS OF MODEL STATE AND COVARIANCES :'
      WRITE(NULOUT,*) '     PREPARATION OF THE OBSERVATIONS'
      CALL COVPROB(INPAC)
      IF(LVERBAN) CALL FLUSH(NULOUT)

!*    2. Loop on observations grouped into uncorrelated packets
!        ------------------------------------------------------


!          Loop on all packets. COVOPOB increments INDLOC,INDWAG
!          (indices within ROBSAR(YOMOBA))

      INDLOC=1
      INDWAG=1
      IF(INPAC.NE.0) THEN
        WRITE(NULOUT,*) '     PROCESSING OF THE ',INPAC,' OBS PACKETS'
        DO JJPAC=1,INPAC
          IF (JJPAC.EQ.INPAC) WRITE(NULOUT,*)' This the last obs 
     &     packet.'
          IF ((INPAC.LT.20).OR.(MOD(JJPAC,10).EQ.0))
     &     WRITE(NULOUT,*)  ' COVANKA : Packet no.',JJPAC,
     &     '  INDLOC=',INDLOC,'  INDWAG=',INDWAG

!*    3. Build observation operator H (+R,z-Hx) with NOBS obs at once
!        ------------------------------------------------------------

          IF (LVERBAN) WRITE(NULOUT,*) 'Building the obs 
     &     operator:INDLOC=',
     &     INDLOC,' INDWAG=',INDWAG,' IOBTODO=',IOBTODO
          CALL COVOPOB(JJPAC,INDLOC,INDWAG,IOBTODO)
          IF(LVERBAN) CALL FLUSH(NULOUT)

          IF(IOBTODO.EQ.0) THEN
            WRITE(NULOUT,*) 'ERROR IN COVANKA : THIS PACKET IS EMPTY'
          ELSE

!*    4. Compute gain matrix K=PHt(R+HPHt)-1
!        -----------------------------------

            IF(LVERBAN) WRITE(NULOUT,*) 'Computing the weight matrix...'
            CALL COVGAIN(IOBTODO)
            IF(LVERBAN) CALL FLUSH(NULOUT)

!*    5. Analysis of the covariance matrix P=(I-KH)P
!        -------------------------------------------

            IF(LVERBAN) WRITE(NULOUT,*) 'Updating the covariances...'
            CALL COVANCO(IOBTODO)

!*    6. Analysis of the model state X=X+K(Z-HX)
!        ---------------------------------------

            IF(LVERBAN) WRITE(NULOUT,*) 'Updating the model state...'
            CALL COVANMO(IOBTODO)

!*    7. Loop on paquets and end
!        -----------------------

          ENDIF
        ENDDO
      ELSE
        WRITE(NULOUT,*) ' Sorry, there is no obs for the EKF analysis.'
      ENDIF

      RETURN
      END SUBROUTINE COVANKA
