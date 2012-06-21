      SUBROUTINE LACUDM(KEND,PCUDWM,PV,PDV1,PDV2)

#ifdef DOC

!      Purpose.
!      --------
!               semi-LAgrangian scheme; Meridian Derivatives
!                      for CUD-5 interpolations.

!**   Interface.
!     ----------
!       *CALL*  *LACUDM(...)

!    Explicit arguments
!    -------------------
!        INPUT:

!          KEND    - Length of the vector to be processed.
!          PCUDWM  - Weights for CUD-5 meridian interpolations.
!          PV      - Vector containing data for one longitude
!                    (for example the values interpolated in longitude).

!        OUTPUT:

!          PDV1    - Meridian derivatives for latitude number 1
!                    (immediatly north of interpolation point).
!          PDV2    - Meridian derivatives for latitude number 2
!                    (immediatly south of interpolation point).

!    Implicit arguments
!    -------------------
!         None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        Called by LAICDD and LAICDT.

!     Reference.
!     ----------


!    Author.
!    -------
!        M. TOLSTYKH
!        Original : 05-94

!     Modifications.
!     --------------
!        K. YESSAD (JAN 1995):
!               - Harmonisation of latitude numbering conventions with
!                 that used in interpolations other than CUD-5.
!               - Strong optimisations (all pre-computable weights are
!                 now computed in the set-up routines SUCUD+SUCUDM).
!        97-06-05   K. YESSAD: F90 rewriting, recover use of LACUDM instead
!                    of CRAY routine SGEMVX which is not available on VPP700.
!     ------------------------------------------------------------------

#endif

!     INPUT:
      INTEGER,INTENT(IN) :: KEND
      REAL,INTENT(IN)    :: PCUDWM(-3:6,2)
      REAL,INTENT(IN)    :: PV(KEND,-3:6)
!     OUTPUT:
      REAL,INTENT(OUT)   :: PDV1(KEND),PDV2(KEND)

!     ------------------------------------------------------------------

!DIR$ IVDEP
!OCL NOVREC
      DO JR = 1, KEND
        PDV1(JR) =   PCUDWM(-3,1)*PV(JR,-3)
     &             + PCUDWM(-2,1)*PV(JR,-2)
     &             + PCUDWM(-1,1)*PV(JR,-1)
     &             + PCUDWM( 0,1)*PV(JR, 0)
     &             + PCUDWM( 1,1)*PV(JR, 1)
     &             + PCUDWM( 2,1)*PV(JR, 2)
     &             + PCUDWM( 3,1)*PV(JR, 3)
     &             + PCUDWM( 4,1)*PV(JR, 4)
     &             + PCUDWM( 5,1)*PV(JR, 5)
     &             + PCUDWM( 6,1)*PV(JR, 6)
        PDV2(JR) =   PCUDWM(-3,2)*PV(JR,-3)
     &             + PCUDWM(-2,2)*PV(JR,-2)
     &             + PCUDWM(-1,2)*PV(JR,-1)
     &             + PCUDWM( 0,2)*PV(JR, 0)
     &             + PCUDWM( 1,2)*PV(JR, 1)
     &             + PCUDWM( 2,2)*PV(JR, 2)
     &             + PCUDWM( 3,2)*PV(JR, 3)
     &             + PCUDWM( 4,2)*PV(JR, 4)
     &             + PCUDWM( 5,2)*PV(JR, 5)
     &             + PCUDWM( 6,2)*PV(JR, 6)
      ENDDO

! ---------------------------------------------------------------

      RETURN
      END SUBROUTINE LACUDM


