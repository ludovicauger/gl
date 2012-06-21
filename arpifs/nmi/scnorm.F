      SUBROUTINE SCNORM(KM,KXMAX,KORDR,PWHOU,POM2,PHIMO)


      USE YOMLUN   , ONLY : NULOUT

#ifdef DOC

!**** *SCNORM* - Normalize normal modes.

!     Purpose.   Normalize normal modes with the pseudo-energy
!     --------


!**   Interface.
!     ----------
!        *CALL* *SCNORM(KM,KXMAX,KORDR,PWHOU,POM2,PHIMO)


!        Explicit arguments :  KM   - zonal wave number
!        --------------------  KXMAX - truncation
!                              KORDR - 3*(KXMAX+1-KM)
!                              PWHOU - eigen-vector matrix for KM
!                              POM2  - omega*2
!                              PHIMO - reference geopotential

!        Implicit arguments :  NONE.
!        --------------------

!     Method.
!     -------

!     Externals.  NONE.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!      P.Courtier and J.F. Geleyn: A global model with varaible
!      resolution. Application to a shallow-water model.
!      Qua.J.Roi.Met.Soc. 1988.

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-05-25
!     ------------------------------------------------------------------
#endif
      REAL PWHOU(KORDR,KORDR)

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF THE NORM.
!              ------------------------


      DO J1=1,KORDR
        ZNORM=0.
        DO J2=1,KXMAX-KM+1
          IN=KM-1+J2

!     * PWHOU(1+..) IS VORTICITY, PWHOU(2+..) IS DIVERGENCE AND
!       PWHOU(3+..) IS GEOPOTENTIAL *

          IF (IN.NE.0) THEN
            ZNORM=ZNORM+(PWHOU(1+3*(J2-1),J1)**2+PWHOU(2+3*(J2-1),J1)**2
     &       +PWHOU(3+3*(J2-1),J1)**2)/REAL(IN*(IN+1))
          ELSE
            ZNORM=ZNORM+(PWHOU(1+3*(J2-1),J1)**2+PWHOU(2+3*(J2-1),J1)**2
     &       +PWHOU(3+3*(J2-1),J1)**2)
          ENDIF
        ENDDO
        ZNORM=ZNORM*POM2**2*PHIMO
        ZNORM=SQRT(ZNORM)
        IF (ZNORM.LE.0.) THEN
          WRITE(NULOUT,FMT='('' NORM OF EIGENMODE IS 0 , J= '',I6)') J1
          ZNORM=1.
          WRITE(NULOUT,FMT='(14(1X,E8.2))')(PWHOU(J2,J1),J2=1,KORDR)
        ENDIF

!     ------------------------------------------------------------------

!*       2.    NORMALISATION.
!              --------------


        DO J2=1,KORDR
          PWHOU(J2,J1)=PWHOU(J2,J1)/ZNORM
        ENDDO

      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SCNORM
