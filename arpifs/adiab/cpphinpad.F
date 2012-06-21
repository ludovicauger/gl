      SUBROUTINE CPPHINPAD(KST,KEND
     &                    ,PUT5,PVT5,PQT5,PQT5L,PQT5M,PRDELP5,PEVEL5
     &                    ,PUT0,PVT0,PQT0,PQT0L,PQT0M,PRDELP0,PEVEL0
     &                    ,PCVGQ5
     &                    ,PCVGQ)

!**** *CPPHINPAD* 

!    Subject.
!    --------
!    Adjoint computation of:
!    - COMPUTATION OF CONVERGENCE OF HUMIDITY  AND PHYSICAL WIND
!      COMPONENTS

!**  Interface.
!    ----------
!     *CALL* *CPPHINPAD*

! ---------------------------------------------------------------------

!    Externals.
!    ----------

!    Method.
!    -------

!    Author.
!    -------
!    96-08-08  M. Janiskova

!    Modifications.
!    --------------

! ---------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,NPROMM

      IMPLICIT LOGICAL (L)


      REAL PUT0(NPROMA,NFLEVG) ,PVT0(NPROMA,NFLEVG)
     &    ,PQT0(NPROMA,NFLEVG) ,PRDELP0(NPROMA,NFLEVG)
     &    ,PQT0L(NPROMA,NFLEVG),PQT0M(NPROMA,NFLEVG)
      REAL PEVEL0(NPROMA,0:NFLEVG)
      REAL PCVGQ (NPROMM,NFLEVG)

      REAL PUT5(NPROMA,NFLEVG) ,PVT5(NPROMA,NFLEVG)
     &    ,PQT5(NPROMA,NFLEVG) ,PRDELP5(NPROMA,NFLEVG)
     &    ,PQT5L(NPROMA,NFLEVG),PQT5M(NPROMA,NFLEVG)
      REAL PEVEL5(NPROMA,0:NFLEVG)
      REAL PCVGQ5(NPROMM,NFLEVG)

      REAL ZED5(NPROMA,NFLEVG)

!*       1.1   ASTRONOMY.

!     This computation was already done in CPPHINPADT


!*    0.1.2 Convergence of humidity and physical wind components.

      DO JLEV=1,NFLEVG
        DO JROF=KST,KEND
          PCVGQ5(JROF,JLEV)=
     &     -PQT5L(JROF,JLEV)*PUT5(JROF,JLEV)
     &     -PQT5M(JROF,JLEV)*PVT5(JROF,JLEV)
        ENDDO
      ENDDO

      DO JLEV=1,NFLEVG-1
        DO JROF=KST,KEND
          ZED5(JROF,JLEV)=.5*PEVEL5(JROF,JLEV)
          PCVGQ5(JROF,JLEV)=PCVGQ5(JROF,JLEV)
     &     +(PQT5(JROF,JLEV)-PQT5(JROF,JLEV+1))
     &     *ZED5(JROF,JLEV)*PRDELP5(JROF,JLEV)

          PCVGQ5(JROF,JLEV+1)=PCVGQ5(JROF,JLEV+1)
     &     +(PQT5(JROF,JLEV)-PQT5(JROF,JLEV+1))
     &     *ZED5(JROF,JLEV)*PRDELP5(JROF,JLEV+1)
        ENDDO
      ENDDO

!*
!     INITIALIZATION OF THE LOCAL VARIABLES

      ZED=0.
!*
!     ---------------------------------------------------------------
!     1.2   CONVERGENCE OF HUMIDITY AND PHYSICAL WIND COMPONENTS.

      DO JLEV=NFLEVG-1,1,-1
        DO JROF=KST,KEND
          PRDELP0(JROF,JLEV+1)=PRDELP0(JROF,JLEV+1)
     &     +(PQT5(JROF,JLEV)-PQT5(JROF,JLEV+1))
     &     *ZED5(JROF,JLEV)*PCVGQ(JROF,JLEV+1)
          ZED=ZED+(PQT5(JROF,JLEV)-PQT5(JROF,JLEV+1))
     &     *PRDELP5(JROF,JLEV+1)*PCVGQ(JROF,JLEV+1)
          PQT0(JROF,JLEV)=PQT0(JROF,JLEV)+ZED5(JROF,JLEV)
     &     *PRDELP5(JROF,JLEV+1)*PCVGQ(JROF,JLEV+1)
          PQT0(JROF,JLEV+1)=PQT0(JROF,JLEV+1)-ZED5(JROF,JLEV)
     &     *PRDELP5(JROF,JLEV+1)*PCVGQ(JROF,JLEV+1)
          PCVGQ(JROF,JLEV+1)=PCVGQ(JROF,JLEV+1)

          PRDELP0(JROF,JLEV)=PRDELP0(JROF,JLEV)
     &     +(PQT5(JROF,JLEV)-PQT5(JROF,JLEV+1))
     &     *ZED5(JROF,JLEV)*PCVGQ(JROF,JLEV)
          ZED=ZED+(PQT5(JROF,JLEV)-PQT5(JROF,JLEV+1))
     &     *PRDELP5(JROF,JLEV)*PCVGQ(JROF,JLEV)
          PQT0(JROF,JLEV)=PQT0(JROF,JLEV)+ZED5(JROF,JLEV)
     &     *PRDELP5(JROF,JLEV)*PCVGQ(JROF,JLEV)
          PQT0(JROF,JLEV+1)=PQT0(JROF,JLEV+1)-ZED5(JROF,JLEV)
     &     *PRDELP5(JROF,JLEV)*PCVGQ(JROF,JLEV)
          PCVGQ(JROF,JLEV)=PCVGQ(JROF,JLEV)

          PEVEL0(JROF,JLEV)=PEVEL0(JROF,JLEV)+.5*ZED
          ZED=0.
        ENDDO
      ENDDO

      DO JLEV=NFLEVG,1,-1
        DO JROF=KST,KEND      
          PUT0(JROF,JLEV)=PUT0(JROF,JLEV)-PQT5L(JROF,JLEV)
     &     *PCVGQ(JROF,JLEV)
          PQT0L(JROF,JLEV)=PQT0L(JROF,JLEV)-PUT5(JROF,JLEV)
     &     *PCVGQ(JROF,JLEV)
          PVT0(JROF,JLEV)=PVT0(JROF,JLEV)-PQT5M(JROF,JLEV)
     &     *PCVGQ(JROF,JLEV)
          PQT0M(JROF,JLEV)=PQT0M(JROF,JLEV)-PVT5(JROF,JLEV)
     &     *PCVGQ(JROF,JLEV)
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE CPPHINPAD
     
