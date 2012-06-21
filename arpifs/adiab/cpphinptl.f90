      SUBROUTINE CPPHINPTL(KST,KEND
     &                    ,PGEMU,PGELAM
     &                    ,PUT5,PVT5,PQT5,PQT5L,PQT5M,PRDELP5,PEVEL5
     &                    ,PUT0,PVT0,PQT0,PQT0L,PQT0M,PRDELP0,PEVEL0
     &                    ,PMU0,PCVGQ5
     &                    ,PCVGQ)

!**** *CPPHINPTL* 

!    Subject.
!    --------
!    Tangent linear of:
!    - COMPUTATION OF SOLAR ANGLE AND CONVERGENCE OF HUMIDITY
!      AND PHYSICAL WIND COMPONENTS

!**  Interface.
!    ----------
!     *CALL* *CPPHINPTL*

! ---------------------------------------------------------------------

!    Externals.
!    ----------

!    Method.
!    -------

!    Author.
!    -------
!    96-08-06 M. Janiskova

!    Modifications.
!    --------------

! ---------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,NPROMM
      USE YOMRIP   , ONLY : RCODEC   ,RSIDEC   ,RCOVSR   ,RSIVSR

      IMPLICIT LOGICAL (L)


      REAL PGEMU(NPROMA ),PGELAM (NPROMA )
     &    ,PMU0 (NPROMA)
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

!*       1.1   ASTRONOMY.

      DO JROF=KST,KEND
        PMU0(JROF)=MAX( RSIDEC*PGEMU(JROF)
     &   -RCODEC*RCOVSR*SQRT(1.-PGEMU(JROF)**2)*COS(PGELAM(JROF))
     &   +RCODEC*RSIVSR*SQRT(1.-PGEMU(JROF)**2)*SIN(PGELAM(JROF))
     &   ,0.)
      ENDDO


!*    1.2   CONVERGENCE OF HUMIDITY AND PHYSICAL WIND COMPONENTS.

      DO JLEV=1,NFLEVG
        DO JROF=KST,KEND
          PCVGQ5(JROF,JLEV)=
     &     -PQT5L(JROF,JLEV)*PUT5(JROF,JLEV)
     &     -PQT5M(JROF,JLEV)*PVT5(JROF,JLEV)
          PCVGQ(JROF,JLEV)=-PQT5L(JROF,JLEV)*PUT0(JROF,JLEV)
     &     -PUT5(JROF,JLEV)*PQT0L(JROF,JLEV)
     &     -PQT5M(JROF,JLEV)*PVT0(JROF,JLEV)
     &     -PVT5(JROF,JLEV)*PQT0M(JROF,JLEV) 
        ENDDO
      ENDDO

      DO JLEV=1,NFLEVG-1
        DO JROF=KST,KEND
          ZED5=.5*PEVEL5(JROF,JLEV)
          ZED=.5*PEVEL0(JROF,JLEV)

          PCVGQ5(JROF,JLEV)=PCVGQ5(JROF,JLEV)
     &     +(PQT5(JROF,JLEV)-PQT5(JROF,JLEV+1))
     &     *ZED5*PRDELP5(JROF,JLEV)
          PCVGQ(JROF,JLEV)=PCVGQ(JROF,JLEV)
     &     +(PQT5(JROF,JLEV)-PQT5(JROF,JLEV+1))*ZED5
     &     *PRDELP0(JROF,JLEV)
     &     +(PQT5(JROF,JLEV)-PQT5(JROF,JLEV+1))
     &     *PRDELP5(JROF,JLEV)*ZED
     &     +ZED5*PRDELP5(JROF,JLEV)*PQT0(JROF,JLEV)
     &     -ZED5*PRDELP5(JROF,JLEV)*PQT0(JROF,JLEV+1)

          PCVGQ5(JROF,JLEV+1)=PCVGQ5(JROF,JLEV+1)
     &     +(PQT5(JROF,JLEV)-PQT5(JROF,JLEV+1))
     &     *ZED5*PRDELP5(JROF,JLEV+1)
          PCVGQ(JROF,JLEV+1)=PCVGQ(JROF,JLEV+1)
     &     +(PQT5(JROF,JLEV)-PQT5(JROF,JLEV+1))*ZED5
     &     *PRDELP0(JROF,JLEV+1)
     &     +(PQT5(JROF,JLEV)-PQT5(JROF,JLEV+1))
     &     *PRDELP5(JROF,JLEV+1)*ZED
     &     +ZED5*PRDELP5(JROF,JLEV+1)*PQT0(JROF,JLEV)
     &     -ZED5*PRDELP5(JROF,JLEV+1)*PQT0(JROF,JLEV+1)
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE CPPHINPTL
