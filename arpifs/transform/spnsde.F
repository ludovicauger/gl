      SUBROUTINE SPNSDE(KM,KFIELD,PEPSNM,PF,PNSD)


      USE YOMDIM   , ONLY : NSMAX    ,NTMAX    ,NLEI1
      USE YOMLAP   , ONLY : RN

#ifdef DOC

!**** *SPNSDE* - Compute North-South derivative in spectral space

!     Purpose.
!     --------
!        In Laplace space compute the the North-south derivative

!**   Interface.
!     ----------
!        CALL SPNSDE(...)

!        Explicit arguments :  KM -zonal wavenumber (input-c)
!        --------------------  KFIELD - number of fields (input-c)
!                              PEPSNM - REPSNM for wavenumber KM (input-c)
!                              PF  (NLEI1,2*KFIELD) - input field (input)
!                              PNSD(NLEI1,2*KFIELD) - N-S derivative (output)
!        Organisation within NLEI1:
!        NLEI1 = NSMAX+4+mod(NSMAX+4+1,2)
!                        overdimensioning
!        1        : n=NSMAX+2
!        2        : n=NSMAX+1
!        3        : n=NSMAX
!        .        :
!        .        :
!        NSMAX+3  : n=0
!        NSMAX+4  : n=-1

!        Implicit arguments :  YOMLAP
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Temperton, 1991, MWR 119 p1303

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-07-01
!        Modified : 97-01-29 M.Hamrud - cleaning/F90
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      INTEGER, INTENT(IN) :: KM,KFIELD
      REAL, INTENT(IN) :: PEPSNM(0:NTMAX+2)
      REAL, INTENT(IN) :: PF(NLEI1,2*KFIELD)
      REAL, INTENT(OUT) :: PNSD(NLEI1,2*KFIELD)


!     ------------------------------------------------------------------

!*       1.    COMPUTE NORTH SOUTH DERIVATIVE.
!              -------------------------------


!*       1.1      COMPUTE

      IF(KM.EQ.0) THEN
        ISKIP = 2
      ELSE
        ISKIP = 1
      ENDIF

      DO JN=KM,NSMAX+1
        IJ = NSMAX+3-JN
        DO J=1,2*KFIELD,ISKIP
          PNSD(IJ,J) = -RN(JN-1)*PEPSNM(JN  )*PF(IJ+1,J)+
     &                  RN(JN+2)*PEPSNM(JN+1)*PF(IJ-1,J)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SPNSDE
