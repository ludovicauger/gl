!  CD YOMDIRS : comdeck correspondant a la NAMELIST NADIRS, contenant
!  ----------   les directives pour le programme OULAN
!  Auteur        : Ph. Caille                                  11/94
!  Modifications :
!    24/08/1999 : Puech D. : atovs
!-----------------------------------------------------------------------
      INTEGER   MSTSATID(JPXSTSAT),MSTPRDID(JPXSTPRD)

      COMMON / YOMDIRS  / NDATE,NRESO,NDIFFM1,NDIFFP1,NDIFFM2,NDIFFP2,
     &                    NRESUPD,NODEPT,NINIT,
     &                    LSYNOP,LSHIP,LSYNOR,LAIREP,LAMDAR,LACAR,
     &                    LSATOB,LSATGEO,LBUOY,LBATHY,LTESAC,LTEMP,
     &                    LTEMPSHIP,LTEMPDROP,LTEMPMOBIL,LPILOT,
     &                    LPILOTSHIP,LPILOTMOBIL,LEUROPROFIL,LPROFILER,
     &                    LSATEM,LTOVS120,LHIRS,LMSU,LSSU,LTVQEP,
     &                    LERS1UWI,LATOVS,LHIRSA,LAMSUA,LAMSUB,LMOD1C,
     &                    LZONEA,LZONEB,LZONEC,LNIVPA,LNIVPB,LNIVPC,
     &                    LINCRE,LRH2Q,LFTSYSUP,
     &                    ALANZA,ALASZA,ALOOZA,ALOEZA,ALANZB,ALASZB,
     &                    ALOOZB,ALOEZB,ALANZC,ALASZC,ALOOZC,ALOEZC,
     &                    NIVPHA,NIVPBA,NIVPHB,NIVPBB,NIVPHC,NIVPBC,
     &                    NBSTSAT,NBSTPRD,MSTSATID,MSTPRDID
!-----------------------------------------------------------------------
