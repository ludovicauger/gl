      SUBROUTINE SUDIL(KNSMAX,KNSMIN,KDGL,KDGNH
     &                 ,KULDILA,KULCONT,KULOUT,PSTRET
     &                 ,LDIMST,KNIMES,KFACTM)

#ifdef DOC

!**** *SUDIL* - Manage computation of dilatation matrix.

!      Purpose.
!      --------
!               Prepares and manage the computation of the dilatation
!           matrix used in the Schmidt transform.
!**    Interface.
!      ----------
!         *CALL *SUDIL*

!      Explicit arguments.
!      -------------------
!            KNSMAX  - Larger truncation                            (input)
!            KNSMIN  - Smaller truncation                           (input)
!            KDGL    - Number of latitudes (must be an even number) (input)
!            KDGNH   - KDGL/2                                       (input)
!            KULDILA - Logical unit for dilatation matrix           (input)
!            KULCONT - Logical unit for contraction matrix          (input)
!            KULOUT  - Logical unit for prints                      (input)
!            PSTRET  - Stretching factor                            (input)
!            LDIMST  - Option of statistics prints when closing     (input)
!                       files containing dilatation matrices.
!            KNIMES  - Mail level for this file.                    (input)
!            KFACTM  - Multiplication factor for this file.         (input)

!      Implicit arguments.
!      -------------------

!      Method.
!      -------
!         See documentation.

!      Reference.
!      ----------
!         Arpege note 19 (in French).

!      Externals.
!      ---------
!         Calls SUPLIS,DILAT,LFIAFM,LFIOUV,LFIFER.
!         Called by SU0YOMB.

!      Author.
!      -------
!         Michel Rochas, DMN.

!      Modifications.
!      --------------
!         Original : 91-01-28.
!         Philippe Courtier: 91-08-07 : Changes the Legendre polynomials
!                                       mapping.
!         D. Giard : 92-12-08 : options when opening LFI files.
!         D. Giard : 93-04-01 : NPM --> NPMS
!         K. YESSAD: 93-05-11 : cleaning, comments put into English.
!         K. YESSAD: 93-07-30 : Call to SUPLIS to compute Legendre
!                               polynomials.
!      R. El Khatib: 97-12-03 : portability of LFI

!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

!     ------------------------------------------------------------------
      DOUBLE PRECISION DLMU(KDGL),DLSINTA(KDGL)
      DOUBLE PRECISION DLPNM(0:KNSMIN,0:KNSMIN)
      DOUBLE PRECISION DLA(0:KNSMIN),DLI(0:KNSMIN)
      DOUBLE PRECISION DLPNMX(0:KNSMAX,0:KNSMAX)
      DOUBLE PRECISION DLAX(0:KNSMAX),DLIX(0:KNSMAX)
      DOUBLE PRECISION DLSIN,DLTAN
!     ZPNM : Legendre polynomials, small truncation (KNSMIN).
      REAL ZPNM(KDGL,(KNSMIN+1)*(KNSMIN+2)/2)
!     ZPNMX: Legendre polynomials, large troncation (KNSMAX).
      REAL ZPNMX(KDGNH,(KNSMIN+1)*(KNSMIN+2)/2
     &                +(KNSMAX-KNSMIN)*(KNSMIN+1))
      REAL ZMU(KDGL),ZW(KDGL),ZMAPP(KDGL)
!     IRDEB: the address of the Legendre Polynomial ZPNM(n,m) is :
!            ZPNM(.,IRDEB(m)+KNSMIN-n).
      INTEGER IRDEB(0:KNSMIN)
!     IRDEBX: the address of the Legendre Polynomial ZPNMX(n,m) is :
!             ZPNMX(.,IRDEBX(m)+KNSMAX-n).
      INTEGER IRDEBX(0:KNSMIN)

      INTEGER, PARAMETER :: JPKS=KIND(ZMU)
      INTEGER, PARAMETER :: JPKD=KIND(DLMU)

!     ------------------------------------------------------------------

!*        1. Initialisations.
!            ----------------

      IF (KDGL.NE.2*KDGNH) THEN
        CALL ABOR1
     &   (' IN SUDIL IT IS NECESSARY TO HAVE KDGL=2*KDGNH.')
      ENDIF

      IQUAD=1
      DLTAN=(1.D0-REAL(PSTRET,JPKD)**2)/(1.D0+REAL(PSTRET,JPKD)**2)
      DLSIN=2.D0*REAL(PSTRET,JPKD)/(1.D0+REAL(PSTRET,JPKD)**2)

      DO JM=0,KNSMIN
        IRDEB(JM)=1+(KNSMIN+1)*(KNSMIN+2)/2-(KNSMIN+1-JM)*(KNSMIN+2-JM)/
     &   2
        IRDEBX(JM)=1+(KNSMAX+1)*(KNSMAX+2)/2-(KNSMAX+1-JM)*(KNSMAX+2-
     &   JM)/2
      ENDDO

      CALL SUGAW(KULOUT,IQUAD,KDGL,ZMU,DLMU,ZW)

!     ------------------------------------------------------------------

!*        2. Computes Legendre Polynomials for troncature KNSMIN.
!            ----------------------------------------------------

!         2.1 Computation of Legendre polynomials for troncature KNSMIN.

      DO JGL=1,KDGNH
        DLSINTA(JGL)=(DLTAN+DLMU(JGL))/(1.D0+DLTAN*DLMU(JGL))
        ZMAPP(JGL)=REAL((DLSIN/(1.D0+DLTAN*DLMU(JGL)))**2,JPKS)
      ENDDO
      DO JGL=1,KDGNH
        IGLS=2*KDGNH-JGL+1
        DLSINTA(IGLS)=(DLTAN-DLMU(JGL))/(1.D0-DLTAN*DLMU(JGL))
        ZMAPP(IGLS)=REAL((DLSIN/(1.D0-DLTAN*DLMU(JGL)))**2,JPKS)
      ENDDO

      CALL SUPLIS(KNSMIN,KNSMIN,KDGL,DLSINTA,.TRUE.,ZPNM,DLPNM,DLA,DLI)

!         2.2 Computation of Legendre polynomials for troncature KNSMAX,
!             then multiplication by Gauss weights.

      CALL SUPLIS
     &   (KNSMIN,KNSMAX,KDGNH,DLMU(1),.TRUE.,ZPNMX,DLPNMX,DLAX,DLIX)

      ISE=0
      DO JM=0,KNSMIN
        DO JN=KNSMAX,JM,-1
          ISE=ISE+1
          DO JGL=1,KDGNH
            ZPNMX(JGL,ISE)=ZPNMX(JGL,ISE)*ZW(JGL)
          ENDDO
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*        3. Computes matrix.
!            ----------------

      IRP=0
      INARI=0
      INAR=KNSMIN+1
      CALL LFIAFM(IRP,KULDILA,KFACTM)
      CALL LFIOUV(IRP,KULDILA,.TRUE.,'MATDILA','NEW',.TRUE.,LDIMST,
     &            KNIMES,INAR,INARI)
      CALL LFIAFM(IRP,KULCONT,KFACTM)
      CALL LFIOUV(IRP,KULCONT,.TRUE.,'MATCONT','NEW',.TRUE.,LDIMST,
     &            KNIMES,INAR,INARI)

!     Auto-documentation :
      CALL LFIINTECR(IRP,KULDILA,'NSMIN',KNSMIN,1)
      CALL LFIINTECR(IRP,KULDILA,'NSMAX',KNSMAX,1)
      CALL LFIECR(IRP,KULDILA,'RSTRET',PSTRET,1)
      CALL LFIINTECR(IRP,KULCONT,'NSMIN',KNSMIN,1)
      CALL LFIINTECR(IRP,KULCONT,'NSMAX',KNSMAX,1)
      CALL LFIECR(IRP,KULCONT,'RSTRET',PSTRET,1)

      DO JM=0,KNSMIN

        CALL DILAT(JM,KNSMAX,KNSMIN,KULDILA,KULCONT,KULOUT,
     &   KDGNH,ZPNM(1,IRDEB(JM)),ZMAPP,ZPNMX(1,IRDEBX(JM)) )

      ENDDO

      CALL LFIFER(IRP,KULDILA,'KEEP')
      CALL LFIFER(IRP,KULCONT,'KEEP')

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUDIL


