      SUBROUTINE WVWG2RG(PIN,KLORG,KLARG,PDXNS,POUT,KRG,KLAGG,KBIG)

!*** *RGW2GG* - INTERPOLATES A FIELD FROM REGULAR TO GAUSSIAN GRID

!     P. VITERBO      E.C.M.W.F.        6/04/89
!     P. VITERBO      E.C.M.W.F.        3/02/92

!                            MODIFICATION TO CONSIDER REDUCED GRIB
!                            AND REMOVE WRAP AROUND
!     J. BIDLOT       E.C.M.W.F.        15/04/97
!                            MODIFICATION TO ALLOW FOR IRREGULAR
!                            LAT-LON GRID FOR WAVE DATA.


!     PURPOSE.
!     --------

!     *RGW2GG* IS CALLED TO CONVERT A FIELD FROM A LAT/LON (REGULAR OR
!     IRREGULAR) GRID TO GAUSSIAN GRID (REDUCED OR FULL).
!     THERE IS NO INTENTION OF
!     GENERALITY. IT IS DESIGNED PRIMARILY FOR USE WITH THE WAVE COUPLING
!     (NOTE IN PARTICULAR THE SCANNING OF THE LATITUDE LINES.
!     NO DISTINCTION IS MADE BETWEEN LAND AND SEA POINTS.
!     !!! IT IS ONLY VALID FOR GLOBAL MODEL GRID !!!

!**   INTERFACE.
!     ----------

!           *RGW2GG* IS CALLED FROM *WCOUPLE*.
!           PARAMETERS - *PIN* - INPUT FIELD IN LAT/LON GRID
!                                    (LATITUDES SCANNED NORTH TO SOUTH)
!                                FOR IRREGULAR GRID, THIS MIGHT MEAN THAT
!                                THE GRID WAS EXTENDED TO THE POLES BY ADDING
!                                GRID POINTS WHICH ARE SPACED REGULARLY FROM
!                                THE LAST LATITUDE OF THE WAVE GRID TO THE POLES
!                        *KLORG* - FIRST DIEMENSION OF PIN
!                        *KLARG* - SECOND DIEMESION OF PIN
!                        *PDXNS* - GRID SPACING FOR EACH LATITUDE FROM
!                                  NORTH TO SOUTH (CANNOT BE ZERO !!!)
!                        *POUT* - OUTPUT FIELD IN GAUSSIAN REDUCED OR FULL GRID
!                                    (LATITUDES SCANNED NORTH TO SOUTH)
!                        *KRG* - EFFECTIVE DIMENSION OF POUT ON RETURN
!                        *KLAGG* - NUMBER OF GAUSSIAN GRID LATITUDES
!                        *KBIG* - MAXIMUN DIEMENSION OF POUT 

!     METHOD.
!     -------

!           FIRST THE VALUES FOR THE REDUCED GAUSSIAN GRID ARE OBTAINED
!     FROM THE INPUT ARRAY *PIN(KLORG,KLARG)* USING BILINEAR INTERPOLATION.
!     THE FINAL REDUCED GRID ARRAY IS RIGHT-PADDED WITH ZERO VALUES.

!     EXTERNAL.
!     ---------

!        *GAUAW* - TO OBTAIN THE GAUSSIAN LATITUDES.

!     REFERENCE.
!     ----------

!        NONE SO FAR.


      USE YOMCST   , ONLY : RPI
      USE YOMGEM   , ONLY : NLOENG
      USE YOMLEG   , ONLY : RLATIG

      REAL PIN(KLORG,KLARG),POUT(KBIG)
      REAL ZLATNS(KLAGG), PDXNS(KLARG), ZCONDX(KLARG) 
      INTEGER INLON(KLARG)


!     1.      DEFINE INFORMATION ON IRREGULAR GRID
!             ------------------------------------

      ZCONS1=REAL(KLARG-1)/180.
      ZDY=1./ZCONS1
      DO ILAT = 1,KLARG
        INLON(ILAT) = NINT(360./PDXNS(ILAT))
        ZCONDX(ILAT) = 1./PDXNS(ILAT)
      ENDDO

!     ------------------------------------------------------------------

!     2.       COMPUTE THE GAUSSIAN LATITUDES.
!              ------- --- -------- ----------


      ZCONS4=180./RPI

      DO JLAT=1,KLAGG
!       ZLATNS(JL)=ASIN(GEMU(1,1,JL))*ZCONS4
        ZLATNS(JLAT)=RLATIG(JLAT)*ZCONS4
      ENDDO

!     ------------------------------------------------------------------

!     3.       SCANS THE OUTPUT ARRAY.
!              ----- --- ------ ------

      KRG=0
      DO JLAT=1,KLAGG

        ZLATG=90.-ZLATNS(JLAT)
        ILAT=ZLATG*ZCONS1
        ILATM=ILAT+1
        ILATP=ILATM+1
        ZDYM=ZLATG-ILAT*ZDY
        ZDYP=ZDY-ZDYM
        ZDYM=ZDYM*ZCONS1
        ZDYP=ZDYP*ZCONS1

        IILO=NLOENG(JLAT)
        ZCONS2=360./REAL(IILO)

        DO JLON=1,IILO
          KRG=KRG+1
          ZLONG=REAL(JLON-1)*ZCONS2

          ILON=INT(ZLONG/PDXNS(ILATM))
          ILONMM=ILON+1
          ILONPM=ILONMM+1
          ZDXMM=ZLONG-ILON*PDXNS(ILATM)
          ZDXPM=PDXNS(ILATM)-ZDXMM
          ZDXMM=ZDXMM*ZCONDX(ILATM)
          ZDXPM=ZDXPM*ZCONDX(ILATM)

          IF (ILONPM.GT.INLON(ILATM)) ILONPM=1

          ILON=INT(ZLONG/PDXNS(ILATP))
          ILONMP=ILON+1
          ILONPP=ILONMP+1
          ZDXMP=ZLONG-ILON*PDXNS(ILATP)
          ZDXPP=PDXNS(ILATP)-ZDXMP
          ZDXMP=ZDXMP*ZCONDX(ILATP)
          ZDXPP=ZDXPP*ZCONDX(ILATP)
          IF (ILONPP.GT.INLON(ILATP)) ILONPP=1

          POUT(KRG)=
     &   (ZDXPM*ZDYP*PIN(ILONMM,ILATM)+
     &    ZDXMM*ZDYP*PIN(ILONPM,ILATM)+
     &    ZDXPP*ZDYM*PIN(ILONMP,ILATP)+
     &    ZDXMP*ZDYM*PIN(ILONPP,ILATP))

        ENDDO

      ENDDO

      RETURN
      END SUBROUTINE WVWG2RG
