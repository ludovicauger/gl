      SUBROUTINE PMAD


!      *PMAD*  - Local predictability model: Adjoint integration.

!     Purpose.
!     --------
!           Adjoint integration.

!     Interface.
!     ----------
!        *CALL* *PMAD*

!        Explicit arguments :
!        --------------------
!         None.

!        Implicit arguments :
!        --------------------
!         None

!     Method.
!     -------
!        See documentation

!     Externals.         SUSPE0   :
!     ----------         CAINAD   : Adjoint of canonical injection
!                        CAININAD : Adjoint of inverse canonical injection
!                        CNT3AD   : Perform adjoint integration
!                        SUGTO0   : Set G to 0


!     Reference.
!     ----------
!        None

!     Author.
!     -------
!        Yves Bouteloup and Rachid Sebbari  *Meteo-France*

!     Modifications.
!     --------------
!        Original : 94-09-30
!     ------------------------------------------------------------------


      USE YOMCVA   , ONLY : NVADIM
      USE YOMPM3A  , ONLY : NCORR
      USE YOMPM3B  , ONLY : RH
      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL(L)

      WRITE(NULOUT,*) '       SUBROUTINE PMAD    '
      WRITE(NULOUT,*) '      ADJOINT INTEGRATION     '

      CALL SUSPE0

      DO JH=1,NCORR
        IPOINT=1+(JH-1)*NVADIM
        CALL CAININAD(NVADIM,RH(IPOINT))
        CALL CNT3AD
        CALL SUGTO0(NVADIM,RH(IPOINT))
        CALL CAINAD(NVADIM,RH(IPOINT))

      ENDDO
      RETURN
      END SUBROUTINE PMAD
