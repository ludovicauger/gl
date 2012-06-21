      SUBROUTINE GTOPTX2(KLAT,KLON,KJJ1,PREL)


      USE YOMCST   , ONLY : RPI      ,RA
      USE YOMCLI   , ONLY : LGLOBE   ,NGLOBX    ,NGLOBY

#ifdef DOC
!     PURPOSE
!     -------

!     This routine calculates the component 11 of the topographic gradient
!     correlation tensor(TGCT)-part one

!     INTERFACE
!     ---------

!     CALL GTOPTX2(KLAT,KLON,PREL)
!        KLAT-number of latitudes
!        KLON-number of longitudes
!        PREL-height of orography (component 11 of symmetric TGCT)

!     METHOD
!     ------

!     The derivatives are calculated using the values from two neighbouring
!     points : LON+N and LON-N for X-derivatives (N is such that the step 
!     is isotropic) 

!     EXTERNALS : None
!     ---------

!     AUTHORS
!     -------

!     E. Cordoneanu 96-12-15 from GTOPT
!
!     MODIFICATIONS
!     -------------
!     N.Pristov & M.El Abed : 30-11-98 Support not global grid (from E. Cordoneanu gtoptx2la)


#endif
      IMPLICIT LOGICAL(L)
      REAL PREL(KLON,KLAT),ZPX2(KLON)

      ZC=RPI/REAL(NGLOBY)
      ZY=2.*RA*ZC
      IF(LGLOBE) THEN
        DO JJ=1,KLAT
          ZSIN=SIN((JJ-0.5)*ZC)
          ZIX=1./ZSIN
          IX=MIN(KLON/4,INT(ZIX))
          ZX=ZY*ZSIN*IX
          IIP=IX-1
          IIM=KLON-IX-1
          DO J=1,KLON
            IXP=1+MOD(J+IIP,KLON)
            IXM=1+MOD(J+IIM,KLON)
            ZPX2(J)=(PREL(IXP,JJ)-PREL(IXM,JJ))/ZX
            ZPX2(J)=ZPX2(J)**2
          ENDDO
          DO J=1,KLON
            PREL(J,JJ)=ZPX2(J)  
          ENDDO
        ENDDO
      ELSE
       DO JJ=1,KLAT
          ZSIN=SIN((JJ+(KJJ1-1)-0.5)*ZC)
          ZIX=1./ZSIN
          IX=MIN(NGLOBX/4,INT(ZIX))
          ZX=2*RPI*RA*ZSIN/NGLOBX
          DO JI=1,KLON
            IXP=MIN(JI+IX,KLON)
            IXM=MAX(JI-IX,1)
            ZPX2(JI)=(PREL(IXP,JJ)-PREL(IXM,JJ))/(ZX*(IXP-IXM))
            ZPX2(JI)=ZPX2(JI)*ZPX2(JI)
          ENDDO
          DO J=1,KLON
            PREL(J,JJ)=ZPX2(J)
          ENDDO
         ENDDO
      ENDIF


      RETURN
      END SUBROUTINE GTOPTX2
