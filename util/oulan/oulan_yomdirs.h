!  CD YOMDIRS : comdeck correspondant a la NAMELIST NADIRS, contenant
!  ----------   les directives pour le programme OULAN
!  Auteur        : Ph. Caille                                  11/94
!  Modifications :
!    24/08/1999 : Puech D.   : atovs
!    07/11/2000 : Ph. Caille : dif. NESDIS/Lannion pour TOVS et ATOVS
!    25/01/2001 : Ph. Caille : extr. CYCLONE, TOVSHIRS, TOVSMSU et
!                              TOVSAMSUA
!-----------------------------------------------------------------------
      INTEGER   MSTSATID(JPXSTSAT),MSTPRDID(JPXSTPRD)

      COMMON / YOMDIRS  /                                               &
     &  NDATE,NRESO,NDIFFM1,NDIFFP1,NDIFFM2,NDIFFP2,NINIT,              &
     &  LSYNOP,LSHIP,LSYNOR,LCYCLONE,LAIREP,LAMDAR,LACAR,               &
     &  LSATOB,LSATGEO,LGEOWIND,L_GPSS_BLACK,                           &
     &  LBUOY,LBATHY,LTESAC,LTEMP,LTEMPSHIP,LTEMPDROP,LTEMPMOBIL,       &
     &  LPILOT,LPILOTSHIP,LPILOTMOBIL,LEUROPROFIL,LPROFILER,            &
     &  LSATEM,LTOVS120,LHIRS,LMSU,LSSU,LTVQEP,LATOVS,LHIRSA,LAMSUA,    &
     &  LAMSUB,LMOD1C,LGPSSOL,                                          &
     &  L_TOVS_NESDIS,L_TOVS_LANNION,L_ATOVS_NESDIS,L_ATOVS_LANNION,    &
     &  LTOVSHIRS,LTOVSMSU,LTOVSAMSUA,LTOVSAMSUB,                       &
     &  LTHIRSTB(19),LTMSUTB(4),LTAMSUATB(15),                          &
     &  LERS1UWI,LSSMI,LSSMIECH,NSSMISAUT,                              &
     &  LZONEA,LZONEB,LZONEC,LNIVPA,LNIVPB,LNIVPC,LRH2Q,LFTSYSUP,       &
     &  ALANZA,ALASZA,ALOOZA,ALOEZA,ALANZB,ALASZB,ALOOZB,ALOEZB,        &
     &  ALANZC,ALASZC,ALOOZC,ALOEZC,                                    &
     &  NIVPHA,NIVPBA,NIVPHB,NIVPBB,NIVPHC,NIVPBC,                      &
     &  NBSTSAT,NBSTPRD,MSTSATID,MSTPRDID,                              &
     &  L_GEOPOINTS,                                                    &
     &  LNEWSYNOPBUFR,LNEWSHIPBUFR,LNEWBUOYBUFR,LNEWTEMPBUFR
!-----------------------------------------------------------------------
