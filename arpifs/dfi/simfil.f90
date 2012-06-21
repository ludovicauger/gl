      SUBROUTINE SIMFIL(KSTEP,LDWIND,PHW)

#ifdef DOC

!**** *SIMFIL* -  Computing simple non-recursive DFI weights

!     Purpose :  Computes filtering weights used during
!     -------    digital filter initialization : ideal low-pass filters


!** Interface :
!   ----------
!              *CALL* *SIMFIL(KSTEP,LDWIND,PHW)*

!              Explicit arguments : KSTEP: number of time-steps in one directono
!              -------------------  LDWIND: using Lanczos window
!                                   PHW: weights

!              Implicit arguments :  None
!              -------------------

!     Method : the cut-off period is equal to the length of integration
!     ------      ( 2*KSTEP*time-step)

!     Externals : None.
!     ---------

!     Reference :     Documentation of ARPEGE/ALADIN
!     ---------

!     Author :        D. Giard    *CNRM/GMAP*
!     ------

!     Modifications :
!     -------------
!        Original : 93-08-26 , from SUEFW
!----------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      REAL PHW(181)
! Everything reset.
      DO J=1,181
        PHW(J)= 0.
      ENDDO
      ZPI=2.*ASIN(1.)
      ZHSUM = 0.
      I=0
      ZKSTEP= REAL(KSTEP)
      ZTETAC= ZPI/ZKSTEP
! Main loop : J=time-step, I=index in PHW, I=KSTEP+1+J
      DO J=-KSTEP,KSTEP
        I= I+1
        ZSTEP= REAL(J)
        IF (J.EQ.0) THEN
          ZH= ZTETAC/ZPI
        ELSE
! Lanczos window
          IF (LDWIND) THEN
            ZH1= ZSTEP*ZPI/(ZKSTEP+1.)
            ZWI= SIN(ZH1)/ZH1
          ELSE
            ZWI= 1.
          ENDIF
! Weight
          ZH1= ZSTEP*ZPI
          ZH2= SIN(ZSTEP*ZTETAC)
          ZH0= ZH2/ZH1
          ZH= ZWI*ZH0
        ENDIF
        ZHSUM= ZHSUM+ZH
        PHW(I)= ZH
      ENDDO
! Normalization : sum of weights= 1
      DO J=1,2*KSTEP+1
        PHW(J)= PHW(J)/ZHSUM
      ENDDO

      RETURN
      END SUBROUTINE SIMFIL


