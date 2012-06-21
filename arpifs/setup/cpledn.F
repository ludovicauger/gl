      SUBROUTINE CPLEDN(KN,KDBLE,PX,DDX,KFLAG,KQUAD,PW,PXN,DDXN,PXMOD)

!**** *CPLEDN* - Routine to compute the Legendre polynomial of degree N

!     Purpose.
!     --------
!           Computes Legendre polynomial of degree N

!**   Interface.
!     ----------
!        *CALL* *CPLEDN(KN,KDBLE,PX,DDX,KFLAG,KQUAD,PW,PXN,DDXN,PXMOD)*

!        Explicit arguments :
!        --------------------
!              KN       :  Degree of the Legendre polynomial
!              KDBLE    :  0, single precision
!                          1, double precision
!              PX       :  abcissa where the computations are performed
!              DDX      :  id in double precision
!              KFLAG    :  When KFLAG.EQ.1 computes the weights
!              KQUAD    :  1 :  Gaussian quadrature
!                       :  2 :  Lobatto  quadrature
!              PW       :  Weight of the quadrature at PXN
!              PXN      :  new abscissa (Newton iteration)
!              DDXN     :  id in double precision
!              PXMOD    :  PXN-PX

!        Implicit arguments :
!        --------------------
!       None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        Michel Rochas, 90-08-30 (Lobatto+cleaning)
!     ------------------------------------------------------------------


      IMPLICIT LOGICAL (L)
      DOUBLE PRECISION DDX,DDXN,DLX,DLK,DLKM1,DLKM2,DLLDN,DLXN,DLMOD
      DOUBLE PRECISION DLG,DLGDN

      INTEGER, PARAMETER :: JPKS=KIND(PX)
      INTEGER, PARAMETER :: JPKD=KIND(DDX)

!      -----------------------------------------------------------------

!*       1. Single precision computations.
!           ------------------------------

      IF(KQUAD.EQ.1)THEN
        IZN=KN
      ELSE
        IZN=KN+1
      ENDIF

      ZK=0.
      DLK=0.
      DLXN=0.
      IF(KDBLE.EQ.0)THEN

!*       1.1   NEWTON ITERATION STEP.

        ZKM2=1
        ZKM1=PX
        ZX=PX
        DO JN=2,IZN
          ZK=(REAL(2*JN-1)*ZX*ZKM1-REAL(JN-1)*ZKM2)/REAL(JN)
          ZKM2=ZKM1
          ZKM1=ZK
        ENDDO
        IF(KQUAD.EQ.1)THEN
          ZKM1=ZKM2
          ZLDN=(REAL(KN)*(ZKM1-ZX*ZK))/(1.-ZX*ZX)
          ZMOD=-ZK/ZLDN
        ELSE
          ZG=ZX*ZKM1-ZKM2
          ZGDN=REAL(KN+2)*ZKM1
          ZMOD=-ZG/ZGDN
        ENDIF
        ZXN=ZX+ZMOD
        PXN=ZXN
        DDXN=REAL(ZXN,JPKD)
        PXMOD=ZMOD

!     ------------------------------------------------------------------

!*         2.    Double precision computations.
!                ------------------------------

      ELSE

!*       2.1   NEWTON ITERATION STEP.

        DLKM2=1.D0
        DLKM1=DDX
        DLX=DDX
        DO JN=2,IZN
          DLK=(REAL(2*JN-1,JPKD)*DLX*DLKM1-REAL(JN-1,JPKD)*DLKM2)/
     &     REAL(JN,JPKD)
          DLKM2=DLKM1
          DLKM1=DLK
        ENDDO
        IF(KQUAD.EQ.1)THEN
          DLKM1=DLKM2
          DLLDN=(REAL(KN,JPKD)*(DLKM1-DLX*DLK))/(1.D0-DLX*DLX)
          DLMOD=-DLK/DLLDN
        ELSE
          DLG=DLX*DLKM1-DLKM2
          DLGDN=REAL(KN+2,JPKD)*DLKM1
          DLMOD=-DLG/DLGDN
        ENDIF
        DLXN=DLX+DLMOD
        PXN=REAL(DLXN,JPKS)
        DDXN=DLXN
        PXMOD=REAL(DLMOD,JPKS)
      ENDIF
!     ------------------------------------------------------------------

!*         3.    Computes weight.
!                ----------------


      IF(KFLAG.EQ.1)THEN
        DLKM2=1.D0
        DLKM1=DLXN
        DLX=DLXN
        DO JN=2,IZN
          DLK=(REAL(2*JN-1,JPKD)*DLX*DLKM1-REAL(JN-1,JPKD)*DLKM2)/
     &     REAL(JN,JPKD)
          DLKM2=DLKM1
          DLKM1=DLK
        ENDDO
        DLKM1=DLKM2
        IF(KQUAD.EQ.1)THEN
          PW=REAL((1.D0-DLX*DLX)/(REAL(KN*KN,JPKD)*DLKM1*DLKM1),JPKS)
        ELSE
          PW=REAL(1.D0/(REAL((KN+1)*(KN+2),JPKD)*DLK*DLK),JPKS)
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CPLEDN
