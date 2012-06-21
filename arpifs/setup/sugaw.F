      SUBROUTINE SUGAW(KULOUT,KQUAD,KN,PL,DDL,PW)

      USE YOMCST   , ONLY : RPI
      USE YOMCT0   , ONLY : NTASKS   ,NPRINTLEV,LMLTSK
      USE YOMMUL   , ONLY : NTSKCA   ,M        ,NSTKSZ   ,NSTKINC

#ifdef DOC

!**** *SUGAW * - Routine to initialize the Gaussian or Lobatto
!                 abcissa and the associated weights

!     Purpose.
!     --------
!           Initialize arrays PL,DDL and PW (quadrature abscissas and weights)
!**   Interface.
!     ----------
!        *CALL* *SUGAW(KULOUT,KQUAD,KN,PL,DDL,PW) *

!        Explicit arguments :
!        --------------------
!           INPUT:
!              KULOUT   :  Logical unit of the OUTPUT
!              KQUAD    :  Type of quadrature, 1 : Gauss, 2 : Lobatto
!              KN       :  Number of Gauss or Lobatto abscissas (poles excluded)
!           OUTPUT:
!              PL (KN)  :  abscissas of Gauss or Lobatto
!              DDL(KN)  :  id in double precision
!              PW (KN)  :  Weights of the Gaussian integration

!     PL (i) is the abscissa i starting from the northern pole, it is
! the cosine of the colatitude of the corresponding row of the collocation
! grid. The poles are excluded in the Lobatto case.

!        Implicit arguments :
!        --------------------
!       None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!      Calls:
!        IMTQL2
!        GAWLM Multitasking interface to Newton loop.
!      Called by SULEG.

!     Reference.
!     ----------

!     ARPEGE Documentation vol.2, ch3.

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original          : 87-10-15
!        Michel Rochas     : 90-08-30
!        Philippe Courtier : 92-12-19 Multitasking
!        Ryad El Khatib    : 94-04-20 Remove unused comdecks pardim and yomdim
!        Mats Hamrud       : 94-08-12 Printing level
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
      REAL PL(KN),PW(KN)
      REAL ZLI(KN),ZT(KN)
      DOUBLEPRECISION DDL(KN)
      REAL ZREG(KN),ZMOD(KN),ZM(KN),ZR(KN)
      INTEGER ITER(KN)
      REAL ZD(KN),ZE(KN),ZZ(KN,KN)
      EXTERNAL GAWLM
!     ------------------------------------------------------------------

!*       1. Initialization.
!           ---------------

      ZPI=RPI
      INS2=KN/2+MOD(KN,2)

      IF(KQUAD.EQ.1)THEN

!*       1.1 Find first approximation of the roots of the
!           Legendre polynomial of degree KN.
        DO JGL=1,INS2
          Z=REAL(4*JGL-1)*ZPI/REAL(4*KN+2)
          PL(JGL)=COS(Z+1./(TAN(Z)*REAL(8*KN**2)))
          ZREG(JGL)=COS(Z)
          ZLI(JGL)=PL(JGL)
        ENDDO

!*       1.2 Find first approximation of the roots of the
!           Legendre polynomial of degree KN using eigen-value property
!***** BLOCK MADE UN-ACTIVE BECAUSE OF PROBLEM WITH HALF
!***** PRECISION SQUARE ROOT (M.HAMRUD)
!120     CONTINUE
!        DO 122 J1=1,KN
!        DO 122 J2=1,KN
!        ZZ(J1,J2)=0.
!122     CONTINUE
!        DO 123 J1=1,KN
!        ZZ(J1,J1)=1.
!        ZD(J1)=0.
!123     CONTINUE
!        ZE(1)=1.
!        DO 125 J1=2,KN
!        IN=J1-1
!        ZE(J1)=FLOAT(IN)/SQRT(FLOAT((2*IN-1)*(2*IN+1)))
!125     CONTINUE
!        CALL IMTQL2(KN,KN,ZD,ZE,ZZ,IER)
!        IF(IER.NE.0)THEN
!          WRITE(KULOUT,*) IER
!          CALL ABOR1('SUGAW')
!        ENDIF
!        DO 127 J1=1,KN
!        IGL=1+KN-J1
!        PL(IGL)=ZD(J1)
!127     CONTINUE
      ELSE

!*       1.3 Find first approximation of the roots of the
!           Legendre polynomial derivative of degree KN+1.
        DO JGL=1,INS2
          Z=REAL(4*JGL+1)*ZPI/REAL(4*KN+6)
          PL(JGL)=COS(Z-1./TAN(Z)/REAL(4*(KN+1)**2))
          ZREG(JGL)=COS(Z)
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!*      2. Computes roots and weights.
!          ---------------------------


      ZEPS=EPSILON(Z)
      M=0
      IF(LMLTSK) THEN
        DO JROC=1,NTASKS-1
          NTSKCA(3,JROC)=JROC
          NTSKCA(5,JROC)=NSTKSZ
          NTSKCA(7,JROC)=NSTKINC
          CALL TSKSTART(NTSKCA(1,JROC),
     &     GAWLM,PL,DDL,PW,ZEPS,KN,KQUAD,ITER,ZMOD)
        ENDDO

        CALL GAWLM(PL,DDL,PW,ZEPS,KN,KQUAD,ITER,ZMOD)

        DO JROC=1,NTASKS-1
          CALL TSKWAIT(NTSKCA(1,JROC))
        ENDDO
      ELSE
        CALL GAWLM(PL,DDL,PW,ZEPS,KN,KQUAD,ITER,ZMOD)
      ENDIF

!DIR$ IVDEP
!OCL NOVREC
      DO JGL=1,KN/2
        ISYM=KN-JGL+1
        PL(ISYM)=-PL(JGL)
        DDL(ISYM)=-DDL(JGL)
        PW(ISYM)=PW(JGL)
      ENDDO

!     ------------------------------------------------------------------

!*      3. Diagnostics.
!          ------------

      IF(KULOUT.NE.-999)THEN
        DO JGL=1,INS2
          ZM(JGL)=(ACOS(PL(JGL))-ACOS(ZLI(JGL)))*6371229.
          ZR(JGL)=(ACOS(PL(JGL))-ACOS(ZREG(JGL)))*6371229.
          ZT(JGL)=ACOS(PL(JGL))*180./ZPI
        ENDDO
      ENDIF

      IALLOW=10
      DO JGL=1,INS2
        IF(ITER(JGL).GT.IALLOW)THEN
          IF(KULOUT.NE.-999)THEN
            WRITE(UNIT=KULOUT,FMT='('' CONVERGENCE FAILED IN SUGAW '')')
            WRITE(UNIT=KULOUT,FMT='('' ALLOWED : '',I4,'' 
     &       NECESSARY : '',
     &       I4)')IALLOW,ITER(JGL)
          ENDIF
          CALL ABOR1(' FAILURE IN SUGAW ')
        ENDIF

        IF(KULOUT.NE.-999.AND.NPRINTLEV.GE.1)THEN
          WRITE(UNIT=KULOUT,FMT=
     &     '('' ROW ='',I4,'' ITERATIONS='',I4,'' ROOT='',F30.20,
     &     '' WEIGHT='',F30.20,'' MODIF :'',E8.2)')JGL,ITER(JGL),PL(JGL)
     &     ,PW(JGL),PL(JGL)-ZLI(JGL)
          WRITE(UNIT=KULOUT,FMT=
     &     '(10X,'' LAST INC. : '',E8.2,'' MODIF IN M : '',F10.3,
     &     '' FROM THE REGULAR GRID : '',F10.3,'' COLAT '',F10.3)')
     &     ZMOD(JGL),ZM(JGL),ZR(JGL),ZT(JGL)
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUGAW
