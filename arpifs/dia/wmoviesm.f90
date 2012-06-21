      SUBROUTINE WMOVIESM (CDCOMM,KLEV,PFPDAT)
!     SUBROUTINE WMOVIESM (CDCOMM,KLEV,PFPDAT,KPARAM)

!**** *WMOVIESM* -

!     Purpose.
!     --------
!     Movies

!**   Interface.
!     ----------
!        *CALL* *WMOVIESM(CDCOMM,KLEV,PFPDAT)

!        Explicit arguments :     PFPDAT - Spectral array
!        --------------------


!     Method.
!     -------
!        See documentation



!     Author.
!     -------
!        Pascal Lamboley *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 92-06-02
!        Modified : 95-12-22 M.Hamrud    Change of ZWRK layout
!        Modified : 97-08-06 P. Lamboley format 4.2
!        Modified : 97-12-15 D. Giard call to espeeresm
!        Modified : 98-03-13 VALPARAISO
!        Modified : 98-06-28 P.Neytchev - remouving never used last 
!                                       dummy argument of routine-KPARAM
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - removal of argument .FALSE. in 'CALL SPEREESM'.
!         - correction of a bug in the computation of ZMIN, ZMAX
!           (ZWRK is a NBDYSZ-array with extra-longitudes and extra-latitudes
!           and not a NGPTOTG-array).
!         - use only the DM-global variables NDGLG, NGPTOTG.
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT   ,NPPPSH
      USE YOMDIM   , ONLY : NDGLG    ,NDLON    ,NSPEC2   ,
     &            NDGUNG   ,NDGUXG   ,NDLUNG   ,NDLUXG   ,NDLSUR
      USE YOMPPC   , ONLY : MPLEV
      USE YOMDYN   , ONLY : TSTEP
      USE YOMCT3   , ONLY : NSTEP
      USE YOMGEM   , ONLY : NLOENG   ,NSTAGP   ,NGPTOTG  ,NBDYSZ

      IMPLICIT LOGICAL (L)
      CHARACTER CDCOMM*(*),CLCOMM *30
      INTEGER KLEV,ISEC,JI,JJ
      REAL PFPDAT (NSPEC2)
      REAL ZWRK(NBDYSZ)
      REAL ZPDG(NDLON,NDGLG)
      REAL ZTIME
      INTEGER (KIND=2) ISHORT(NGPTOTG)
      INTEGER (KIND=4) JLEV,IBITS,ICOMPRESS
      REAL ZWRKGA(NGPTOTG)

      INQUIRE (NPPPSH,OPENED=LLOPEN)
      IF (.NOT.LLOPEN) CALL WMOVIEH

!     Write out comments
      CLCOMM=CDCOMM
      ISEC=NSTEP*TSTEP
      ZTIME=REAL(NSTEP)*TSTEP/3600.
      IF (KLEV.GE.0) THEN
        WRITE (NULOUT,100) CLCOMM,ZTIME,ISEC,KLEV,MPLEV(KLEV)
      ELSE
!      KLEV=-1 : SEA PRESSURE (NO LEVEL !)
        WRITE (NULOUT,100) CLCOMM,ZTIME,ISEC
      ENDIF
100   FORMAT ('WMOVIE : WRITING ',A,'. TIME=',F6.2,' (',I8,'s).',:,
     &          ' LEVEL ',I2,' (',I6,' Pa ).')

      ZEPS=EPSILON(1.)*100.
      IBITS=16
      ICOMPRESS=0
      CALL SPEREESM (1,1,PFPDAT,ZWRK)
      ZMIN=ZWRK(1+NSTAGP(1))
      ZMAX=ZMIN
      DO JGL=1,NDGLG
        ILOSTA=NSTAGP(JGL)+1
        ILOEND=NSTAGP(JGL)+NLOENG(JGL)
        ZMIN=MIN(ZMIN,MINVAL(ZWRK(ILOSTA:ILOEND)))
        ZMAX=MAX(ZMAX,MAXVAL(ZWRK(ILOSTA:ILOEND)))
      ENDDO
      IF (ZMAX-ZMIN.LT.ZEPS) THEN
        ZRA=1.
      ELSE
        ZRA=65534./(ZMAX-ZMIN)
      ENDIF
      ZRB=-ZRA*(ZMAX+ZMIN)*0.5
      IROF=1
      DO IROF=1,NGPTOTG
         ISHORT(IROF)=NINT(ZRA*ZWRK(IROF)+ZRB)
      ENDDO
      JLEV=MPLEV(KLEV)
      CALL WRIMOPH(NSTEP,TSTEP,JLEV,CLCOMM,IBITS,
     &             ICOMPRESS,ZRA,ZRB,ISHORT,NGPTOTG,NPPPSH)

      RETURN
      END SUBROUTINE WMOVIESM
