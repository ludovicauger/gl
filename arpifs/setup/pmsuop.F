      SUBROUTINE PMSUOP(KTIEN,KT,KLON,KGL,PRES,PARAM)


!      *PMSUOP*  - Local predictability model: Setup obs operator.

!     Purpose.
!     --------
!           Setup local obs operator.

!     Interface.
!     ----------
!        *CALL* *PMSUOP(KT,KLON,KGL)*

!        Explicit arguments :     KT        : Time coordinate
!        --------------------     KLON  KGL : Space coordinate
!                                 PARAM     : Value of parameter


!        Implicit arguments :
!        --------------------
!         None

!     Method.
!     -------
!        See documentation

!     Externals.         PMRTRA   : Read trajectory
!     ----------         PMOPAD   : Adjoint of local postpro operator


!     Reference.
!     ----------
!        None

!     Author.
!     -------
!        Yves Bouteloup and Rachid Sebbari  *Meteo-France*

!     Modifications.
!     --------------
!        Original : 94-09-30
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!        Modified : 95-12-22 M.Hamrud    Change of ZH layout
!                   95-12-25 Y.Bouteloup Use of Geopotentiel
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - removal of .FALSE. in 'CALL SPEREESM'.
!	          98-12-03 P.Neytchev, adding of ZOROG in calls to 
!                                      PMOP and PMOPAD
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NDLSM    ,NFLEV    ,NSPEC2
      USE YOMCVA   , ONLY : NVADIM
      USE YOMPM3A  , ONLY : LVERT    ,NCORR    ,MPARAM
      USE YOMPM3B  , ONLY : RH       ,VARI
      USE YOMSP    , ONLY : SPVOR    ,SPT      ,SPSP
      USE YOMLUN   , ONLY : NULOUT
      USE YOMGEM   , ONLY : NSTAGP   ,NBDYSZ
      USE YOMCAIN  , ONLY : CAININ

      IMPLICIT LOGICAL(L)


      REAL ZH(NBDYSZ)
      REAL ZHS(NSPEC2),ZQ(NFLEV)
      REAL ZPHYS(NDLON,NDGL),ZTG(0:NFLEV)
      REAL ZSPEC(NSPEC2),ZTF(0:NFLEV),ZDTF(0:NFLEV)
      INTEGER KLON,KGL

      WRITE(NULOUT,*) '  ------>   PMSUOP : Initialize Obs operaror'


!     Initialisation of the spectral fields to 0

      CALL SUSPE0


!     Copy into global fields


      IPLUS=(NCORR-1)/2
      ILON=KLON-IPLUS
      DO JH=1,NCORR
        IF (ILON.GT.NDLON) ILON=ILON-NDLON
        IF (ILON.LT.1    ) ILON=NDLON+ILON 

        IF (.NOT.LVERT) THEN      

!     Read trajectory and compute gradient

          CALL PMRTRA(KT,ILON,KGL,ZOROG,PSOL,ZTF,ZTG,ZQ)
          DO JLEV=0,NFLEV
            ZDTF(JLEV)=0.
          ENDDO 
          IF (MPARAM.EQ.129) THEN
            CALL PMOPZ(PRES,ZOROG,PSOL,PARAM,ZTG,ZQ)
          ELSE   
            CALL PMOP(PRES,ZOROG,PSOL,PARAM,ZTF)
          ENDIF   
          WRITE(0,*) '  '
          WRITE(0,*) ' Param : ',PARAM
          WRITE(0,*) '  '
          ZDTPP=1.
          ZDPSOL=0.
          CALL PMOPAD(PRES,ZOROG,ZDPSOL,ZDTPP,ZDTF,PSOL,ZTF)
        ENDIF

!     1 ----> : 3D field (Temperature or geopotentiel)

        IF (.NOT.LVERT) THEN
          WRITE(0,*) ' PRES  : ',PRES
          IF (KT.EQ.0) VARI(KTIEN,0)=0.
        ENDIF   
        DO JLEV=1,NFLEV
          IF (.NOT.LVERT) THEN   
            IF (KT.EQ.0) THEN
              VARI(KTIEN,0)=VARI(KTIEN,0)+VARI(KTIEN,JLEV)*ZDTF(JLEV)
            ENDIF   
            WRITE(0,*) 'JLEV   : ',JLEV,'   ZDTF  : ',ZDTF(JLEV)
          ENDIF   

          ZH(:)=0.0
          IF (.NOT.LVERT) THEN
            ZH(KLON+NSTAGP(KGL))=ZDTF(JLEV)
          ELSEIF (JLEV.EQ.JH) THEN
            ZH(KLON+NSTAGP(KGL))=1.
          ENDIF      

          CALL REESPESM (1,1,ZHS,ZH)
          CALL SPEREESM (1,1,ZHS,ZH)
          DO JLON=1,NDLON
            DO JGL=1,NDGL
              ZPHYS(JLON,JGL)=ZH(JLON+NSTAGP(JGL))
            ENDDO
          ENDDO
          CALL SPERAD (ZPHYS,ZSPEC)

          IF (MPARAM.EQ.130) THEN        
            DO JSE=1,NSPEC2
              SPT(JLEV,JSE)=ZSPEC(JSE)
            ENDDO
          ELSEIF (MPARAM.EQ.129) THEN 
            DO JSE=1,NSPEC2
              SPVOR(JLEV,JSE)=ZSPEC(JSE)
            ENDDO
          ELSE
            WRITE(0,*) 'MPARAM Improper : ',MPARAM
            STOP
          ENDIF      

        ENDDO

!     2 ----> : Surface pressure

        DO JGL=NDGSA,NDGEN
          DO JLON=0,NDLSM
            ZH(JLON+NSTAGP(JGL))=0.
          ENDDO
        ENDDO
        IF (.NOT. LVERT) ZH(KLON+NSTAGP(KGL))=ZDPSOL
        CALL REESPESM (1,1,ZHS,ZH)
        CALL SPEREESM (1,1,ZHS,ZH)
        DO JLON=1,NDLON
          DO JGL=1,NDGL
            ZPHYS(JLON,JGL)=ZH(JLON+NSTAGP(JGL))
          ENDDO
        ENDDO
        CALL SPERAD (ZPHYS,ZSPEC)

        DO JSE=1,NSPEC2
!     SPSP(JSE)=ZSPEC(JSE)
          SPSP(JSE)=0.
        ENDDO

!     Write in work array

        IPOINT= (JH-1)*NVADIM
        CALL CAININ (RH(IPOINT+1:IPOINT+NVADIM))
        ILON=ILON+1

      ENDDO


!     End

      RETURN
      END SUBROUTINE PMSUOP
