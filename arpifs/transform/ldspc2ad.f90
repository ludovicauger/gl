      SUBROUTINE LDSPC2AD(CDCONF,KM,PEPSNM,POA1,POA2)


      USE YOMDIM   , ONLY : NFLEVL   ,NTMAX    ,NLED2    ,NLED4    ,
     &            NLED5

#ifdef DOC

!**** *LDSPC2AD* - Spectral computations in direct Legendre transform

!     Purpose.
!     --------
!        To compute vorticity divergence from u and v after the direct
!       Legendre transform.

!**   Interface.
!     ----------
!        CALL LDSPC2AD(CDCONF,KM,PEPSNM,POA1,POA2)

!        Explicit arguments :  CDCONF - configuration of work
!        --------------------  KM - zonal wave-number
!                              PEPSNM - REPSNM for wavenumber
!                              POA1 - spectral fields for zonal
!                                      wavenumber KM (basic var.)
!                              POA2 - spectral fields for zonal
!                                      wavenumber KM (vor. div.)

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.  UVTVD - u and v to vorticity divertgence
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-07-01
!        M.Hamrud : 94-11-01 New conf 'G' - vor,div->vor,div
!                            instead of u,v->vor,div
!        L.Isaksen: 96-02-20 Adapted for Message Passing
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      CHARACTER*1 CDCONF
      REAL POA1(NLED4,NLED2),       POA2(NLED4,NLED5)
      REAL PEPSNM(0:NTMAX+2)

!     ------------------------------------------------------------------

!*       1.   SKIP IF NO LEVELS ARE HANDLED BY THIS PE (MESSAGE PASSING)
!             ----------------------------------------------------------

      IF (NFLEVL.EQ.0) RETURN

!     ------------------------------------------------------------------

!*       1.1   SET PART OF POA1 CONTAINING U AND V TO 0.
!              -----------------------------------------

      POA1(:,1:4*NFLEVL)=0.0

!     ------------------------------------------------------------------

!*       2.    COMPUTE VORTICITY AND DIVERGENCE FROM U AND V.
!              ----------------------------------------------

      IV=2*NFLEVL+1
      IDIV=2*NFLEVL+1

      IF (CDCONF.EQ.'A' .OR. CDCONF.EQ.'B' .OR. CDCONF.EQ.'C'
     &    .OR. CDCONF.EQ.'T') THEN

        CALL UVTVDAD(KM,NFLEVL,PEPSNM,POA1(1,1),POA1(1,IV),POA2(1,1),
     &               POA2(1,IDIV))

      ELSEIF(CDCONF.EQ.'G') THEN
        DO J2=1,4*NFLEVL
          DO J1=1,NLED4
            POA1(J1,J2)=POA1(J1,J2)+POA2(J1,J2)
          ENDDO       
        ENDDO       
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LDSPC2AD

