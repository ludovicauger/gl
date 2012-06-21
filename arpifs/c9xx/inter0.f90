      SUBROUTINE INTER0(KLAT,KLON,KLAT0,KLON0,PSTRET,KPP)

#ifdef DOC
!     PURPOSE.
!     --------
!       Determination of the size of interpolation boxes.

!**   INTERFACE.
!     ----------
!       CALL INTER0 (KLAT,KLON,KLAT0,KLON0,PSTRET,KPP)
!     Input :
!       KLAT  = number of latitudes  of the final grid (model)
!       KLON  = number of longitudes of the final grid (model)
!       KLAT0 = number of latitudes  of the initial grid (data)
!       KLON0 = number of longitudes of the initial grid (data)
!       PSTRET= stretching factor
!     Output :
!       KPP   = size of the box

!     METHOD.
!     -------
!       KPP is odd and at least max( KLAT0*PSTRET/KLAT , KLON0*PSTRET/KLON )

!     EXTERNALS : None.
!     ----------

!     AUTHORS.
!     --------
!         D. Giard  MARCH 97 (from INCLI0)

#endif
      IMPLICIT LOGICAL(L)

      ZEPS=1.E-12
      ZLAT= REAL(KLAT0)*PSTRET/REAL(MAX(1,KLAT))
      ZLON= REAL(KLON0)*PSTRET/REAL(MAX(1,KLON))
      ZP= MAX(ZLAT,ZLON)
      IP= MAX(1,INT(ZP))
      IF ((ABS(IP-ZP).LE.ZEPS) .AND. (MOD(IP,2).EQ.1)) THEN
        KPP= IP
      ELSE
        KPP= ((IP+1)/2)*2+1
      ENDIF

      RETURN
      END SUBROUTINE INTER0


