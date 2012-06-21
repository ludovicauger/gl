      SUBROUTINE DILAT(KM,KNSMAX,KNSMIN,KULDILA,KULCONT,KULOUT,
     &           KDGNH,PNM,PMAPP,PRPNM)

#ifdef DOC

!**** *DILAT* - Computes dilatation matrix.

!      Purpose.
!      --------
!               Computes dilatation matrix for schmidt transform.

!**    Interface.
!      ----------
!         *CALL *DILAT(KM,KNSMAX,KNSMIN,KULDILA,KULCONT,KULOUT,
!                KDGNH,PNM,PMAPP,PRPNM)

!      Explicit Arguments :
!      --------------------
!           INPUT:
!            KM      - Zonal wave number
!            KNSMAX  - Larger truncation
!            KNSMIN  - smaller truncation
!            KULDILA - Logical unit for dilatation matrix
!            KULCONT - Logical unit for contraction matrix
!            KULOUT  - Logical unit for prints
!            KDGNH   - number of points on an hemisphere
!            PNM     - Legendre polynomials small truncation
!            PMAPP   - Mapping factor
!            PRPNM   - Legendre polynomials large truncation


!      Implicit arguments :
!      --------------------

!      Method.
!      -------
!         See documentation.

!      Reference.
!      ----------
!         Arpege note 19 (in French).

!      Externals.
!      ----------
!         Calls MXMAOP, LFIECR.
!         Is called by SUDIL.

!      Author.
!      -------
!         Michel Rochas, DMN.

!      Modifications.
!      --------------
!         Original : 91-01-28.
!         =07-08-91= Philippe Courtier. Changes Leg. polynomials mapping
!         K. YESSAD: 93-05-11 : cleaning, comments put into English.

!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

!     INPUT:
      REAL PNM  (2*KDGNH,KNSMIN-KM+1)
      REAL PRPNM(  KDGNH,KNSMAX-KM+1)
      REAL ZP(KNSMAX-KM+1)
      REAL ZPNMN(  KDGNH,KNSMIN-KM+1)
      REAL ZPNMS(  KDGNH,KNSMIN-KM+1)
      REAL PMAPP(2*KDGNH)
!     LOCAL:
      REAL ZNOR  (KNSMAX-KM+1,KNSMIN-KM+1)
      REAL ZSUD  (KNSMAX-KM+1,KNSMIN-KM+1)
      REAL ZALPHA(KNSMAX-KM+1,KNSMIN-KM+1)
      REAL ZBETA (KNSMAX-KM+1,KNSMIN-KM+1)
      REAL ZRESUL(KNSMIN-KM+1,KNSMIN-KM+1)
      CHARACTER*16 CLDILA
!     ------------------------------------------------------------------

!*        0. Array ZP.
!            ---------
      DO JS=1,KNSMAX-KM+1
        ZP(JS)=REAL(2*MOD(JS+KNSMAX-KM,2)-1)
      ENDDO

!     ------------------------------------------------------------------

!*        1. Matrix BETA.
!            ------------

!*    1.1 Prepare Legendre polynomials small truncation.

      DO JN=KM,KNSMIN
        IR=KNSMIN-JN+1
        DO JGL=1,KDGNH
          IGLS=2*KDGNH-JGL+1
          ZPNMN(JGL,IR)=PNM(JGL,IR)
          ZPNMS(JGL,IR)=PNM(IGLS,IR)
        ENDDO
      ENDDO

!*    1.2 Computes matrix ZNOR and ZSUD.

      CALL MXMAOP(PRPNM,KDGNH,1,ZPNMN,1,KDGNH,ZNOR ,1,KNSMAX-KM+1,
     &   KNSMAX-KM+1,KDGNH,KNSMIN-KM+1)
      CALL MXMAOP(PRPNM,KDGNH,1,ZPNMS,1,KDGNH,ZSUD ,1,KNSMAX-KM+1,
     &   KNSMAX-KM+1,KDGNH,KNSMIN-KM+1)

!*    1.3 Computes matrix ZBETA.

      DO JN=KM,KNSMIN
        IR=KNSMIN-JN+1
        IR2=JN+1-KM
        DO JS=1,KNSMAX-KM+1
          ZBETA(KNSMAX+2-KM-JS,IR2)=ZNOR(JS,IR)+ZP(JS)*ZSUD(JS,IR)
        ENDDO
      ENDDO
!     ------------------------------------------------------------------

!*        2. Matrix ALPHA.
!            -------------

!*    2.1 Prepare Legendre polynomials small truncation.

      DO JN=KM,KNSMIN
        IR=KNSMIN-JN+1
        DO JGL=1,KDGNH
          IGLS=2*KDGNH-JGL+1
          ZPNMN(JGL,IR)=PNM(JGL,IR)*PMAPP(JGL)
          ZPNMS(JGL,IR)=PNM(IGLS,IR)*PMAPP(IGLS)
        ENDDO
      ENDDO

!*    2.2 Computes matrix ZNOR and ZSUD.

      CALL MXMAOP(PRPNM,KDGNH,1,ZPNMN,1,KDGNH,ZNOR ,1,KNSMAX-KM+1,
     &   KNSMAX-KM+1,KDGNH,KNSMIN-KM+1)
      CALL MXMAOP(PRPNM,KDGNH,1,ZPNMS,1,KDGNH,ZSUD ,1,KNSMAX-KM+1,
     &   KNSMAX-KM+1,KDGNH,KNSMIN-KM+1)

!*    2.3 Computes matrix ZALPHA.

      DO JN=KM,KNSMIN
        IR=KNSMIN-JN+1
        IR2=JN+1-KM
        DO JS=1,KNSMAX-KM+1
          ZALPHA(KNSMAX+2-KM-JS,IR2)=ZNOR(JS,IR)+ZP(JS)*ZSUD(JS,IR)
        ENDDO
      ENDDO
!     ------------------------------------------------------------------

!*        3. Test quality of matrix alpha and beta.
!            --------------------------------------

      CALL MXMAOP(ZBETA,KNSMAX-KM+1,1 ,ZALPHA,1,KNSMAX-KM+1
     &  ,ZRESUL,1,KNSMIN-KM+1,
     &   KNSMIN-KM+1,KNSMAX-KM+1,KNSMIN-KM+1)
      ZMAX=0.
      DO JN1=1,KNSMIN-KM+1
        ZRESUL(JN1,JN1)=ZRESUL(JN1,JN1)-1.
        DO JN2=1,KNSMIN-KM+1
          ZMAX=MAX(ZMAX,ABS(ZRESUL(JN1,JN2)))
        ENDDO
      ENDDO
      WRITE(KULOUT,'(A,I4,A,E10.3)')
     &  ' ZONAL WAVE NUMBER ',KM,' DEVIATION FROM IDENTITY MATRIX ',ZMAX
!     ------------------------------------------------------------------

!*        4. Writes matrix on LFI files.
!            ---------------------------

      WRITE (CLDILA,'(A,I5.4)') 'WNUM',KM
      IREP=0
      CALL LFIECR(IREP,KULDILA,CLDILA,ZBETA,
     & (KNSMIN+1-KM)*(KNSMAX+1-KM))
      CALL LFIECR(IREP,KULCONT,CLDILA,ZALPHA,
     & (KNSMIN+1-KM)*(KNSMAX+1-KM))

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE DILAT


