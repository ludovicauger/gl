      SUBROUTINE GTOPTY2(KLAT,KLON,PREL)


      USE YOMCST   , ONLY : RPI      ,RA
      USE YOMCLI   , ONLY : LGLOBE   ,NGLOBY

#ifdef DOC
!     PURPOSE
!     -------

!     This routine calculates the component 22 of the topographic gradient
!     correlation tensor(TGCT)-part one

!     INTERFACE
!     ---------

!     CALL GTOPTY2(KLAT,KLON,PREL)
!        KLAT-number of latitudes
!        KLON-number of longitudes
!        PREL-height of orography (component 22 of symmetric TGCT)

!     METHOD
!     ------

!     The derivatives are calculated using the values from two neighbouring
!     points : LAT+1 and LAT-1 for Y-derivatives

!     EXTERNALS : None
!     ---------

!     AUTHORS
!     -------

!     E. Cordoneanu 96-12-15 from GTOPT
!     MODIFICATIONS
!     ------------
!     N.Pristov & M.El Abed : 30-11-98 Support not global grid (from E. Cordoneanu gtopty2la)

#endif
      IMPLICIT LOGICAL(L)
      REAL PREL(KLON,KLAT),ZPY2(KLON,2)

      ZC=RPI/REAL(NGLOBY)
      ZY=2.*RA*ZC

!  First latitude circle
      IF (LGLOBE) THEN
        DO J=1,KLON
          IL=1+MOD(J-1+KLON/2,KLON)     
          ZPY2(J,1)=(PREL(IL,1)-PREL(J,2))/ZY
          ZPY2(J,1)=ZPY2(J,1)**2
        ENDDO
      ELSE
        DO JI=1,KLON
          ZPY2(JI,1)=(PREL(JI,1)-PREL(JI,2))/ZY/2.
          ZPY2(JI,1)=ZPY2(JI,1)**2
        ENDDO
      ENDIF

!  Internal latitude circles

      DO JJ=2,KLAT-1
        DO J=1,KLON
          ZPY2(J,2)=(PREL(J,JJ-1)-PREL(J,JJ+1))/ZY
          ZPY2(J,2)=ZPY2(J,2)**2
        ENDDO
        DO J=1,KLON
          PREL(J,JJ-1)=ZPY2(J,1)
          ZPY2(J,1)=ZPY2(J,2)
        ENDDO
      ENDDO

!  Last latitude circle
      IF (LGLOBE) THEN
        DO J=1,KLON
          IL=1+MOD(J-1+KLON/2,KLON)
          ZPY2(J,2)=(PREL(J,KLAT-1)-PREL(IL,KLAT))/ZY
          ZPY2(J,2)=ZPY2(J,2)**2
        ENDDO
      ELSE
        DO J=1,KLON
          ZPY2(J,2)=(PREL(J,KLAT-1)-PREL(J,KLAT))/ZY/2.
          ZPY2(J,2)=ZPY2(J,2)**2
        ENDDO
      ENDIF


      DO J=1,KLON
        PREL(J,KLAT-1)=ZPY2(J,1)
        PREL(J,KLAT  )=ZPY2(J,2)
      ENDDO

      RETURN
      END SUBROUTINE GTOPTY2
