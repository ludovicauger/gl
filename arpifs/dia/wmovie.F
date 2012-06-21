      SUBROUTINE WMOVIE (CDCOMM,KLEV,PFPDAT)

!**** *WMOVIE* -

!     Purpose.
!     --------
!     Movies

!**   Interface.
!     ----------
!        *CALL* *WMOVIE(CDCOMM,KLEV,PFPDAT)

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
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT   ,NPPPSH
      USE YOMDIM   , ONLY : NDGL     ,NDGLG    ,NDLON    ,NSPEC2   ,
     &            NDGUNG   ,NDGUXG   ,NDLUNG   ,NDLUXG
      USE YOMPPC   , ONLY : MPLEV
      USE YOMDYN   , ONLY : TSTEP
      USE YOMCT3   , ONLY : NSTEP
      USE YOMGEM   , ONLY : NLOENG   ,NSTAGP   ,NGPTOTG  ,NBDYSZ
      USE YOMCT0   , ONLY : LELAM

      IMPLICIT LOGICAL (L)
      CHARACTER CDCOMM*(*),CLCOMM *30
      INTEGER KLEV,ISEC,JI,JJ
      REAL PFPDAT (NSPEC2)
      REAL ZWRK(NBDYSZ)
      REAL ZPDG(NDLON,NDGL)
      REAL ZTIME
      INTEGER(2) ISHORT(NGPTOTG)

      INQUIRE (NPPPSH,OPENED=LLOPEN)
      IF (.NOT.LLOPEN) CALL WMOVIEH

!     Write out comments
      CLCOMM=CDCOMM
      ISEC=NSTEP*TSTEP
      ZTIME=REAL(NSTEP)*TSTEP/3600.
      IF (KLEV.GE.0) THEN
        WRITE (NULOUT,100) CLCOMM,ZTIME,ISEC,KLEV,MPLEV(KLEV)
      ELSE
!        KLEV=-1 : SEA PRESSURE (NO LEVEL !)
        WRITE (NULOUT,100) CLCOMM,ZTIME,ISEC
      ENDIF
100   FORMAT ('WMOVIE : WRITING ',A,'. TIME=',F6.2,' (',I8,'s).',:,
     &        ' LEVEL ',I2,' (',I6,' Pa ).')

      ZEPS=EPSILON(1.)*100.
      IBITS=16
      ICOMPRESS=0
      IF (.NOT.LELAM) THEN
        CALL SPEREESM (1,1,PFPDAT,ZWRK,.FALSE.)
        ZMIN=ZWRK(1+NSTAGP(1))
        ZMAX=ZMIN
        DO JGL=1,NDGLG
          ZMIN=MIN(ZMIN,MINVAL(ZWRK(1+NSTAGP(JGL):
     &     NLOENG(JGL)+NSTAGP(JGL))))
          ZMAX=MAX(ZMAX,MAXVAL(ZWRK(1+NSTAGP(JGL):
     &     NLOENG(JGL)+NSTAGP(JGL))))
        ENDDO
        IF (ZMAX-ZMIN.LT.ZEPS) THEN
          ZRA=1.
        ELSE
          ZRA=65534./(ZMAX-ZMIN)
        ENDIF
        ZRB=-ZRA*(ZMAX+ZMIN)*0.5
        IROF=1
        DO JGL=1,NDGLG
          DO JLON=1,NLOENG(JGL)
            ISHORT(IROF)=NINT(ZRA*ZWRK(JLON+NSTAGP(JGL))+ZRB)
            IROF=IROF+1
          ENDDO
        ENDDO
        ILEV=MPLEV(KLEV)
        WRITE (NPPPSH) NSTEP,TSTEP,ILEV,CLCOMM,IBITS,ICOMPRESS,ZRA,ZRB
        WRITE (NPPPSH) (ISHORT(JI),JI=1,NGPTOTG)
      ELSE
        CALL ESPEREESM (1,1,PFPDAT,ZWRK)
        ZMIN=ZWRK(NDLUNG+NSTAGP(NDGUNG))
        ZMAX=ZMIN
        DO JGL=NDGUNG,NDGUXG
          ZMIN=MIN(ZMIN,MINVAL(ZWRK(NDLUNG+NSTAGP(JGL):
     &     NDLUXG+NSTAGP(JGL))))
          ZMAX=MAX(ZMAX,MAXVAL(ZWRK(NDLUNG+NSTAGP(JGL):
     &     NDLUXG+NSTAGP(JGL))))
        ENDDO
        IF (ZMAX-ZMIN.LT.ZEPS) THEN
          ZRA=1.
        ELSE
          ZRA=65534./(ZMAX-ZMIN)
        ENDIF
        ZRB=-ZRA*(ZMAX+ZMIN)*0.5
        IROF=1
        DO JGL=NDGUNG,NDGUXG
          DO JLON=NDLUNG,NDLUXG
            ISHORT(IROF)=NINT(ZRA*ZWRK(JLON+NSTAGP(JGL))+ZRB)
            IROF=IROF+1
          ENDDO
        ENDDO
        ILEV=MPLEV(KLEV)
        WRITE (NPPPSH) NSTEP,TSTEP,ILEV,CLCOMM,IBITS,ICOMPRESS,ZRA,ZRB
        WRITE (NPPPSH) (ISHORT(JI),JI=1,(NDGUXG-NDGUNG+1)*
     &                                  (NDLUXG-NDLUNG+1))
      ENDIF


      RETURN
      END SUBROUTINE WMOVIE
