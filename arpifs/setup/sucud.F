      SUBROUTINE SUCUD


      USE YOMLUN   , ONLY : NULOUT
      USE YOMDYN   , ONLY : RCUDWL   ,RCUDWM

#ifdef DOC

!      Purpose.
!      --------
!               Semi-LAgrangian scheme; initialisation of coefficients
!                 to compute derivatives used in CUD-5 interpolations.

!**   Interface.
!     ----------
!       *CALL*  *SUCUD

!    Explicit arguments
!    -------------------
!        none

!    Implicit arguments
!    -------------------
!         None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Calls SUCUDM
!        Called by SUDYN

!     Reference.
!     ----------


!    Author.
!    -------
!        K. YESSAD.

!     Modifications.
!     --------------
!        Original : 01-95
!     ------------------------------------------------------------------

#endif


      REAL ZVL(-7:7,-7:7)
      REAL ZVM(-3:6,-3:6)

      IDEBL=-7
      IENDL=7

      DO JN=-7,7
        DO JR=-7,7
          IF (JR.EQ.JN) THEN
            ZVL(JR,JN)=1.
          ELSE
            ZVL(JR,JN)=0.
          ENDIF
        ENDDO
      ENDDO

      CALL SUCUDL(IDEBL,IENDL,ZVL,RCUDWL(-7))

      IDEBM=-3
      IENDM=6

      DO JN=-3,6
        DO JR=-3,6
          IF (JR.EQ.JN) THEN
            ZVM(JR,JN)=1.
          ELSE
            ZVM(JR,JN)=0.
          ENDIF
        ENDDO
      ENDDO

      CALL SUCUDM(IDEBM,IENDM,ZVM,RCUDWM(-3,1),RCUDWM(-3,2))

      WRITE (NULOUT,*)
      WRITE (NULOUT,*) ' SUCUD: coefficients for CUD-5 derivatives.'
      WRITE (NULOUT,*) '  1) Weights for zonal derivatives:'
      WRITE (NULOUT,'(1X,A,1X,E20.14)') '   RCUDWL(-7)=',RCUDWL(-7)
      WRITE (NULOUT,'(1X,A,1X,E20.14)') '   RCUDWL(-6)=',RCUDWL(-6)
      WRITE (NULOUT,'(1X,A,1X,E20.14)') '   RCUDWL(-5)=',RCUDWL(-5)
      WRITE (NULOUT,'(1X,A,1X,E20.14)') '   RCUDWL(-4)=',RCUDWL(-4)
      WRITE (NULOUT,'(1X,A,1X,E20.14)') '   RCUDWL(-3)=',RCUDWL(-3)
      WRITE (NULOUT,'(1X,A,1X,E20.14)') '   RCUDWL(-2)=',RCUDWL(-2)
      WRITE (NULOUT,'(1X,A,1X,E20.14)') '   RCUDWL(-1)=',RCUDWL(-1)
      WRITE (NULOUT,'(1X,A,1X,E20.14)') '   RCUDWL( 0)=',RCUDWL( 0)
      WRITE (NULOUT,'(1X,A,1X,E20.14)') '   RCUDWL( 1)=',RCUDWL( 1)
      WRITE (NULOUT,'(1X,A,1X,E20.14)') '   RCUDWL( 2)=',RCUDWL( 2)
      WRITE (NULOUT,'(1X,A,1X,E20.14)') '   RCUDWL( 3)=',RCUDWL( 3)
      WRITE (NULOUT,'(1X,A,1X,E20.14)') '   RCUDWL( 4)=',RCUDWL( 4)
      WRITE (NULOUT,'(1X,A,1X,E20.14)') '   RCUDWL( 5)=',RCUDWL( 5)
      WRITE (NULOUT,'(1X,A,1X,E20.14)') '   RCUDWL( 6)=',RCUDWL( 6)
      WRITE (NULOUT,'(1X,A,1X,E20.14)') '   RCUDWL( 7)=',RCUDWL( 7)
      WRITE (NULOUT,*) '  2) Weights for meridian derivatives:'
      WRITE (NULOUT,'(1X,A,1X,E20.14,A,1X,E20.14)')
     &   '   RCUDWM(-3,1)=',RCUDWM(-3,1),
     &   ';  RCUDWM(-3,2)=',RCUDWM(-3,2)
      WRITE (NULOUT,'(1X,A,1X,E20.14,A,1X,E20.14)')
     &   '   RCUDWM(-2,1)=',RCUDWM(-2,1),
     &   ';  RCUDWM(-2,2)=',RCUDWM(-2,2)
      WRITE (NULOUT,'(1X,A,1X,E20.14,A,1X,E20.14)')
     &   '   RCUDWM(-1,1)=',RCUDWM(-1,1),
     &   ';  RCUDWM(-1,2)=',RCUDWM(-1,2)
      WRITE (NULOUT,'(1X,A,1X,E20.14,A,1X,E20.14)')
     &   '   RCUDWM( 0,1)=',RCUDWM( 0,1),
     &   ';  RCUDWM( 0,2)=',RCUDWM( 0,2)
      WRITE (NULOUT,'(1X,A,1X,E20.14,A,1X,E20.14)')
     &   '   RCUDWM( 1,1)=',RCUDWM( 1,1),
     &   ';  RCUDWM( 1,2)=',RCUDWM( 1,2)
      WRITE (NULOUT,'(1X,A,1X,E20.14,A,1X,E20.14)')
     &   '   RCUDWM( 2,1)=',RCUDWM( 2,1),
     &   ';  RCUDWM( 2,2)=',RCUDWM( 2,2)
      WRITE (NULOUT,'(1X,A,1X,E20.14,A,1X,E20.14)')
     &   '   RCUDWM( 3,1)=',RCUDWM( 3,1),
     &   ';  RCUDWM( 3,2)=',RCUDWM( 3,2)
      WRITE (NULOUT,'(1X,A,1X,E20.14,A,1X,E20.14)')
     &   '   RCUDWM( 4,1)=',RCUDWM( 4,1),
     &   ';  RCUDWM( 4,2)=',RCUDWM( 4,2)
      WRITE (NULOUT,'(1X,A,1X,E20.14,A,1X,E20.14)')
     &   '   RCUDWM( 5,1)=',RCUDWM( 5,1),
     &   ';  RCUDWM( 5,2)=',RCUDWM( 5,2)
      WRITE (NULOUT,'(1X,A,1X,E20.14,A,1X,E20.14)')
     &   '   RCUDWM( 6,1)=',RCUDWM( 6,1),
     &   ';  RCUDWM( 6,2)=',RCUDWM( 6,2)
      WRITE (NULOUT,*)

      RETURN
      END SUBROUTINE SUCUD
