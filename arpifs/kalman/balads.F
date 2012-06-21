      SUBROUTINE BALADS(LDADD,PNOR,KFIELD,KFLSUR,KUMP,
     &                  KSMAX,KASM0,KSPEC2,PVOR,PZ)

!**** *BALADS*  - Selfadjoint linear balance equation

!     Purpose.
!     --------
!           vorticity to equivalent perturbation height conversion

!**   Interface.
!     ----------
!        *CALL* *BALADS(LDADD,PNOR,KFIELD,KFLSUR,KUMP,KSMAX,KASM0,KSPEC2,PVOR:input,
!                      PZ:output)

!     Explicit arguments :
!     --------------------
!      Input:
!        LDADD switch : true if operator is additive,
!                       false if PZ is overwritten
!        PNOR normalization factor of PZ (1 for Phi, 1/RG for height)
!        KFIELD number of fields to process
!        KFLSUR array dimension
!        KUMP number of spectral zonal waves handled by this PE
!        KSMAX truncation n of spectral arrays
!        KASM0(0:KSMAX) index of spectral array coeff (n,m) for each m
!        KSPEC2 dimension of spectral arrays=(ksmax+1)*(ksmax+2)
!        PVOR(KFLSUR,KSPEC2) input vorticity fields
!        PZ(KFLSUR,KSPEC2) equivalent height perturbations in geostrophic
!                      framework including beta effect

!     Implicit arguments :
!     --------------------
!        None

!     Method.
!     -------
!       Solve linear balance equation in spectral space
!       to convert vorticity into geopotential.
!       WARNING: the mean height PZ(KASM0(0)) is set to zero regardless
!          of LDADD. One should set it to 5560m for z500 field.
!          (In the adjoint, the mean vorticity gradient is always zero.)
!       Method. See Rochas,la Meteorologie, V-17-1971,p.32
!       solve lapin.div(f.grad.lapin.dzeta)=phi
!       using normalized spectral functions, expressions for
!       lapin,muYmn,dYmn/dmu,f in spectral coordinates,
!       spheric div-> 2romega.mu.dzeta+2romega(1-mu2)dpsi/dmu=lapphi
!       Nota Bene : the discretisation is such that the operator is
!        self adjoint and invertible (though it is ill-conditioned)

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        Rochas,la Meteorologie, V-17-1971,p.32 (in French).
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 92-03-27 Francois Bouttier
!        Modified : 93-12-21 F.Bouttier coherence SUSPECB for stretching
!                   94-09-05 F.Bouttier for compatibility with stretched
!                          3DVAR (designed to replace FLTLBAL/FLTLBALAD)
!                   95-10-12 F.Veerse add KFLSUR dummy argument
!                   96-03-07 P.Courtier  call BALADSM
!                   96-04-04 L.Isaksen   Adapted for message passing
!     ------------------------------------------------------------------

      USE YOMLAP   , ONLY : MYMS

      IMPLICIT LOGICAL(L)
      LOGICAL LDADD
      REAL PNOR
      REAL PVOR(KFLSUR,KSPEC2),PZ(KFLSUR,KSPEC2)
      INTEGER KASM0(0:KSMAX)
      REAL ZVOR(2,0:KSMAX),ZZ(2,0:KSMAX)
!     -----------------------------------------------------------------

!*    1. SOLVE LINEAR BALANCE EQUATION.
!        ------------------------------

      DO JF=1,KFIELD
        DO JMLOC=1,KUMP 
          IM=MYMS(JMLOC)

!       Interface to input array

          DO JI=1,2
            DO JN=IM,KSMAX
              ZVOR(JI,JN)=PVOR(JF,KASM0(IM)+(JN-IM)*2+JI-1)
            ENDDO
          ENDDO

!         Linear balance equation

          CALL BALADSM(PNOR,IM,KSMAX,ZVOR(1,IM),ZZ(1,IM)) 

!         Interface to output array

          IF(LDADD)THEN
            DO JI=1,2
              DO JN=IM,KSMAX
                PZ(JF,KASM0(IM)+(JN-IM)*2+JI-1)=
     &            PZ(JF,KASM0(IM)+(JN-IM)*2+JI-1)+ZZ(JI,JN)
              ENDDO
            ENDDO
          ELSE
            DO JI=1,2
              DO JN=IM,KSMAX    
                PZ(JF,KASM0(IM)+(JN-IM)*2+JI-1)=ZZ(JI,JN)
              ENDDO
            ENDDO
          ENDIF
        ENDDO                     
      ENDDO
      RETURN
      END SUBROUTINE BALADS
