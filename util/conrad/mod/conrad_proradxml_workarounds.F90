!! $Id$

!! Copyright (C) 2010-2012, met.no.
!! 
!! This file is part of CONRAD.
!!
!! CONRAD is free software: you can redistribute it and/or modify
!! it under the terms of the GNU General Public License as published by
!! the Free Software Foundation, either version 2 of the License, or
!! (at your option) any later version.
!!
!! CONRAD is distributed in the hope that it will be useful,
!! but WITHOUT ANY WARRANTY; without even the implied warranty of
!! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!! GNU General Public License for more details.
!!
!! You should have received a copy of the GNU General Public License
!! along with CONRAD.  If not, see <http://www.gnu.org/licenses/>.

!>
!! @file conrad_proradxml_workarounds.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! @date Wed Feb  8 11:16:44 2012
!! 
!! @brief Extra routines that provides specific (temporary)
!! workarounds to assist the conversion of PRORAD XML files. 
!! 
!<

!>
!! @brief Extra routines that provides specific (temporary)
!! workarounds to assist the conversion of PRORAD XML files. 
!! 
!! @verbatim
!! Changelog
!! 2012-02-08 Initial, broken off from conrad_proradxml_conv.F90
!!            (MartinG)
!! 2012-03-05 Use COUT,CERR, workarounds for area name and wmoid
!!            (MartinG)
!! 2012-05-04 Added workarounds for some SK, CZ, PL radars (MartinG)
!! @endverbatim
!<

!! nohas Hasvik
!! noand Andøya
!! norst Røst
!! norsa Rissa
!! nobml Bømlo
!! nohgb Hægebostad
!! noosl Oslo
!! nohur Hurum
!! nober Berlevåg  
!! 
!! 2032 sekir Kiruna
!! 2092 selul Luleå
!! 2200 seosu Östersund
!! 2262 seovi Örnsköldsvik
!! 2334 sehud Hudiksvall
!! 2430 selek Leksand   
!! 2451 searl Arlanda   
!! 2588 sease Ase
!! 2570 sevil Vilebo    
!! 2600 sevar Vara
!! 2606 seang Ängelholm
!! 2666 sekkr Karlskrona  
!! 
!! fikor Korpo
!! fivan Vantaa
!! fianj Anjalankoski
!! fiika Ikaalinen
!! fikuo Kuopio
!! fivim Vimpeli
!! fiuta Utajärvi
!! filuo Luosto
!! dkbor Bornholm
!! dkste Stevns
!! dksin Sindal
!! dkrom Rømø
!! nldbl De Bilt
!! nldhl Den Helder
!! eetal Tallinn
!! eesur Sürgavere
!! lvrix Riga
!! plleg Legionowo
!! plpoz Poznan
!! plgda Gdansk
!! plswi Swidwin
!! plrze Rzeszow
!! plbrz Brzuchania
!! plram Ramza
!! plpas Pastewnik
!! 

module conrad_proradxml_workarounds

  ! conrad stuff
  use conrad_types,only:conrad_cartesian_meta,conrad_polar_meta,conrad_flags
  use conrad_kinds,only:kindOfByteInt
  use conrad_constants,only:cmiss,rmiss,imiss,&
       &CTRUE,CFALSE,CUNSET,&
       &NULL,CRITICAL,ERROR,WARN,INFO,INFO2,&
       &DEBUG,DEBUG2,LOOP1,LOOP2,&
       &SPEED_OF_LIGHT,&
       &CONRAD_DATATYPE_VR,CONRAD_DATATYPE_DBZ
  use conrad_vars,only:COUT,CERR,CWRN
  use conrad_statuscodes        ! utilize same status codes as conrad

  ! prorad stuff
  ! @warning prorad_types_mod also defines kindOfInt,kindOfReal,
  ! kindOfByteInt,charLen. Leads to ambiguous definitions?
#ifdef PRORAD
  use prorad_types_mod          ! in prorad-f90.f90 (prorad_api)
#else
  use conrad_kinds
#endif


  implicit none
  save
  private

  public::ensureWMOID,ensureEssentials,ensureAreaName

  !> Module name
  character(len=28),parameter::modname='CONRAD_PRORADXML_WRKARND'
  integer,public::cpwverbosity = INFO!<verbosity level
  
 
  interface ensureVal
     module procedure ensureValReal
  end interface

  interface ensureWMOID
     module procedure ensureWMOIDconrad
#ifdef PRORAD
     module procedure ensureWMOIDprorad
#endif
  end interface

  interface ensureAreaName
     module procedure ensureAreaNameConrad
#ifdef PRORAD
     module procedure ensureAreaNameProrad
#endif
  end interface

  interface ensureEssentials
     module procedure ensureEssentialsCart
     module procedure ensureEssentialsPolar
  end interface
  
contains

  ! ------------------------------------------------------------------
  ! Hacks and workarounds
  ! ------------------------------------------------------------------

#ifdef PRORAD
  !> 
  !! A hack to make sure WMOID is set in the prorad structures, even
  !! if it is missing from the prorad types. Reads 'sitename' and
  !! 'area' to determine WMOID from a predefined list.
  !! @param prorad The prorad product, polar volume or ppi slice
  !! 
  !<  
  subroutine ensureWMOIDprorad(prorad,status)
    implicit none
    type(prorad_radarprod_meta_st),intent(inout)::prorad  
    integer,optional,intent(out)::status    !< return value

    integer::iret    !< return value
    character(len=18),parameter::subname = "ensureWMOIDprorad"

    if(present(status))status = STATUSOK

    if(prorad%radarinfo_st%wmoid > 0.) return

    if (prorad%radarinfo_st%wmoid <= 0) then
       if(cpwverbosity>=WARN)write(COUT,*) modname,subname,&
            & "Warning: Trying to get WMO Id from area name '",&
            &trim(prorad%area),"'"
       prorad%radarinfo_st%wmoid = getWMOIDfromAreaName(prorad%area)
    endif

    if (prorad%radarinfo_st%wmoid <= 0) then
       if(cpwverbosity>=WARN)write(COUT,*) modname,subname,&
            & "Warning: Trying to get WMO Id from sitename '",&
            &trim(prorad%radarinfo_st%sitename),"'"
       prorad%radarinfo_st%wmoid = &
            & getWMOIDfromSiteName(prorad%radarinfo_st%sitename,iret)
    endif

    if(prorad%radarinfo_st%wmoid > 0&
         & .and.cpwverbosity>=WARN) write(COUT,*) modname,subname,&
         &"Found WMO Id: ", prorad%radarinfo_st%wmoid

    if(present(status))then
       if(prorad%radarinfo_st%wmoid <= 0) status = ERRUNKNOWNERROR
       return
    endif
  end subroutine ensureWMOIDprorad
#endif

#ifdef PRORAD
  !> 
  !! A hack to make sure WMOID is set in the prorad structures, even
  !! if it is missing from the prorad types. Reads 'sitename' and
  !! 'area' to determine WMOID from a predefined list.
  !! @param prorad The prorad product, polar volume or ppi slice
  !! 
  !<  
  subroutine ensureAreaNameProrad(prorad,status)
    type(prorad_radarprod_meta_st),intent(inout)::prorad  
    integer,optional,intent(out)::status    !< return value

    integer::iret    !< return value
    character(len=24),parameter::subname = "ensureAreaNameProrad"

    if(present(status))status = STATUSOK

    if(cpwverbosity>=WARN)write(COUT,*) modname,subname,&
         &"Overwriting areaname from static list based on wmoid."

    prorad%area = getAreaNameFromWMOID(prorad%radarinfo_st%wmoid,iret)
    if(present(status))status = iret

  end subroutine ensureAreaNameProrad
#endif

  !> 
  !! A hack to make sure area name is set in the prorad structures, even
  !! if it is missing from the prorad types. Reads WMOID to determine
  !! WMOID from a predefined list.
  !! @param conrad The conrad product
  !! 
  !<  
  subroutine ensureAreaNameConrad(conrad,status)
    type(conrad_polar_meta),intent(inout)::conrad
    integer,optional,intent(out)::status    !< return value

    integer::iret    !< return value
    character(len=24),parameter::subname = "ensureAreaNameConrad"

    if(present(status))status = STATUSOK

    if(conrad%radarinfo%areaname /= "" &
         & .and. conrad%radarinfo%areaname /= cmiss) then
       if(cpwverbosity>=WARN)write(COUT,*) modname,subname,&
            &"Overwriting areaname from static list based on wmoid."
       
       conrad%radarinfo%areaname = &
            & getAreaNameFromWMOID(conrad%radarinfo%wmoid,iret)
       if(present(status))status = iret
    else
       if(cpwverbosity>=INFO2)write(COUT,*) modname,subname,&
            &"Areaname already set, keeping it:",&
            &trim(conrad%radarinfo%areaname)
    endif

  end subroutine ensureAreaNameConrad


  !> 
  !! A hack to make sure WMOID is set in the conrad structures, even
  !! if it is missing from the prorad types. Reads 'sitename' and
  !! 'area' to determine WMOID from a predefined list.
  !! @param conrad The conrad polar product
  !! 
  !<  
  subroutine ensureWMOIDconrad(conrad,status)
    implicit none
    type(conrad_polar_meta),intent(inout)::conrad
    integer,optional,intent(out)::status    !< return value

    integer::iret    !< return value
    character(len=18),parameter::subname = "ensureWMOIDconrad"

    if(present(status)) status = STATUSOK

    if(conrad%radarinfo%wmoid > 0) return

    if (conrad%radarinfo%wmoid <= 0) then
       if(cpwverbosity>=WARN)write(COUT,*) modname,subname,&
            & "Warning: Trying to get WMO Id from sitename '",&
            &trim(conrad%radarinfo%sitename),"'"
       conrad%radarinfo%wmoid = &
            & getWMOIDfromSiteName(conrad%radarinfo%sitename,iret)
    endif

    if(conrad%radarinfo%wmoid > 0 &
         & .and.cpwverbosity>=WARN) write(COUT,*) modname,subname,&
         &"Found WMO Id: ", conrad%radarinfo%wmoid

    if(present(status) .and. (conrad%radarinfo%wmoid <= 0)) &
         & status = ERRUNKNOWNERROR

  end subroutine ensureWMOIDconrad

  !> 
  !! Function to get WMOID from site name
  !! @param sitename Site name
  !! 
  !! @return wmoid
  !<
  function getWMOIDfromSiteName(sitename,status)
    character(len=255)     ::sitename
    integer,intent(out)::status    !< return value
    integer(kind=kindOfInt)::getWMOIDfromSiteName
    character(len=32),parameter::subname = "getWMOIDfromSiteName"

    status=STATUSOK
    getWMOIDfromSiteName=-1
    select case(trim(sitename))
    case("Bomlo")
       getWMOIDfromSiteName=01405
    case("Hasvik")
       getWMOIDfromSiteName=01042
    case("Hegebostad")
       getWMOIDfromSiteName=01438
    case("Oslo")
       getWMOIDfromSiteName=01499
    case("Rissa") 
       getWMOIDfromSiteName=01247
    case("Rost")
       getWMOIDfromSiteName=01104
    case("Andoy","Andoya") 
       getWMOIDfromSiteName=01018
    case("Stad") 
       getWMOIDfromSiteName=01206
    case("Hurum") 
       getWMOIDfromSiteName=01498
    case("Berlevag") 
       getWMOIDfromSiteName=01079
    case default
       if(cpwverbosity>=DEBUG)write(COUT,*) modname,subname,&
            & "Warning: Getting WMO Id from &
            &sitename failed: ",trim(sitename)
       status=WARNGENERAL
    endselect
  end function getWMOIDfromSiteName

  !> 
  !! Function to get WMOID from area name
  !! @param areaname Area name
  !! @todo Create a dictionary and combine with getAreaNameFromWMOID
  !! @return wmoid
  !<
  function getWMOIDfromAreaName(areaname)
    character(len=255)     ::areaname
    integer(kind=kindOfInt)::getWMOIDfromAreaName
    character(len=32),parameter::subname = "getWMOIDfromAreaName"
    getWMOIDfromAreaName=-1
    select case(trim(areaname))
    case("nober")! *** NORWAY ***
       getWMOIDfromAreaName=01079 !Berlevåg  
    case("nobml")
       getWMOIDfromAreaName=01405 !Bømlo     
    case("nohas")
       getWMOIDfromAreaName=01042 !Hasvik    
    case("nohgb")
       getWMOIDfromAreaName=01438 !Hægebostad
    case("noosl")
       getWMOIDfromAreaName=01499 !Oslo
    case("norsa") 
       getWMOIDfromAreaName=01247 !Rissa     
    case("norst")
       getWMOIDfromAreaName=01104 !Røst      
    case("noand") 
       getWMOIDfromAreaName=01018 !Andøya    
    case("nosta") 
       getWMOIDfromAreaName=01206 !Stad
    case("nohur") 
       getWMOIDfromAreaName=01498 !Hurum
    case("sekir") ! *** SWEDEN ***
       getWMOIDfromAreaName=02032 !Kiruna      
    case("selul") 
       getWMOIDfromAreaName=02092 !Luleå       
    case("seosu")
       getWMOIDfromAreaName=02200 !Östersund   
    case("seovi")
       getWMOIDfromAreaName=02262 !Örnsköldsvik
    case("sehud")
       getWMOIDfromAreaName=02334 !Hudiksvall  
    case("selek")
       getWMOIDfromAreaName=02430 !Leksand     
    case("searl")
       getWMOIDfromAreaName=02451 !Arlanda     
    case("sease")
       getWMOIDfromAreaName=02588 !Ase         
    case("sevil")
       getWMOIDfromAreaName=02570 !Vilebo      
    case("sevar")
       getWMOIDfromAreaName=02600 !Vara        
    case("seang")
       getWMOIDfromAreaName=02606 !Ängelholm   
    case("sekkr")
       getWMOIDfromAreaName=02666 !Karlskrona  
    case("plleg")
       getWMOIDfromAreaName=12374
    case("plram")
       getWMOIDfromAreaName=12514
    case("plpas")
       getWMOIDfromAreaName=12544
    case("plrze")
       getWMOIDfromAreaName=12579
    case("plpoz")
       getWMOIDfromAreaName=12331
    case("plswi")
       getWMOIDfromAreaName=12220
    case("plgda")
       getWMOIDfromAreaName=12151
    case("plbrz")
       getWMOIDfromAreaName=12568
    case("skjav")
       getWMOIDfromAreaName=11812
    case("skkoj")
       getWMOIDfromAreaName=11958
    case("silis")
       getWMOIDfromAreaName=14024
    case("czska")
       getWMOIDfromAreaName=11718
    case("czbrd")
       getWMOIDfromAreaName=11480
    case("lvrix")
       getWMOIDfromAreaName=26422
    case("nldbl")
       getWMOIDfromAreaName=06260
    case("nldhl")
       getWMOIDfromAreaName=06234
    case("hubud")
       getWMOIDfromAreaName=12843
    case("hunap")
       getWMOIDfromAreaName=12892
    case("hupog")
       getWMOIDfromAreaName=12921
    case("grimi")
       getWMOIDfromAreaName=16821
    case("grand")
       getWMOIDfromAreaName=16682
    case("grlar")
       getWMOIDfromAreaName=16648
    case("grthe")
       getWMOIDfromAreaName=16622
    case("graig")
       getWMOIDfromAreaName=16822
    case("grakt")
       getWMOIDfromAreaName=16823
    case("grxri")
       getWMOIDfromAreaName=16824
    case("grast")
       getWMOIDfromAreaName=16825
    case("deemd")
       getWMOIDfromAreaName=10204
    case("deham")
       getWMOIDfromAreaName=10147
    case("deros")
       getWMOIDfromAreaName=10169
    case("dehan")
       getWMOIDfromAreaName=10338
    case("debln")
       getWMOIDfromAreaName=10384
    case("deess")
       getWMOIDfromAreaName=10410
    case("defld")
       getWMOIDfromAreaName=10440
    case("deumd")
       getWMOIDfromAreaName=10356
    case("xxx"  )
       getWMOIDfromAreaName=10629
    case("deneu")
       getWMOIDfromAreaName=10557
    case("dedrs")
       getWMOIDfromAreaName=10488
    case("denhb")
       getWMOIDfromAreaName=10605
    case("detur")
       getWMOIDfromAreaName=10832
    case("deeis")
       getWMOIDfromAreaName=10780
    case("deflg")
       getWMOIDfromAreaName=10908
    case("demuc")
       getWMOIDfromAreaName=10871
    case("frbor")
       getWMOIDfromAreaName=07510
    case("frbou")
       getWMOIDfromAreaName=07255
    case("frgre")
       getWMOIDfromAreaName=07436
    case("frcae")
       getWMOIDfromAreaName=07129
    case("frnan")
       getWMOIDfromAreaName=07182
    case("frnim")
       getWMOIDfromAreaName=07658
    case("frtou")
       getWMOIDfromAreaName=07629
    case("frtra")
       getWMOIDfromAreaName=07145
    case("frtro")
       getWMOIDfromAreaName=07167
    case("frlep")
       getWMOIDfromAreaName=07461
    case("frtre")
       getWMOIDfromAreaName=07223
    case("frbol")
       getWMOIDfromAreaName=07569
    case("frpla")
       getWMOIDfromAreaName=07108
    case("fropo")
       getWMOIDfromAreaName=07745
    case("frniz")
       getWMOIDfromAreaName=07381
    case("frcol")
       getWMOIDfromAreaName=07671
    case("frale")
       getWMOIDfromAreaName=07774
    case("frmcl")
       getWMOIDfromAreaName=07637
    case("frave")
       getWMOIDfromAreaName=07083
    case("frche")
       getWMOIDfromAreaName=07336
    case("frbla")
       getWMOIDfromAreaName=07274
    case("frmom")
       getWMOIDfromAreaName=07606
    case("dkste")
       getWMOIDfromAreaName=06180
    case("dkrom")
       getWMOIDfromAreaName=00000
    case("dksin")
       getWMOIDfromAreaName=00000
    case("dkbor")
       getWMOIDfromAreaName=00000
    case("dkvir")
       getWMOIDfromAreaName=00000
    case("bezav")
       getWMOIDfromAreaName=06451
    case("bewid")
       getWMOIDfromAreaName=06477
    case("atrau")
       getWMOIDfromAreaName=11038
    case("atfel")
       getWMOIDfromAreaName=11052
    case("atpat")
       getWMOIDfromAreaName=11126
    case("atzir")
       getWMOIDfromAreaName=11164
    case("atval")
       getWMOIDfromAreaName=11124
    case("eehar")
       getWMOIDfromAreaName=26038
    case("eesyr")
       getWMOIDfromAreaName=26232 
    case default
       if(cpwverbosity>=DEBUG)write(COUT,*) modname,subname, &
            &"Warning: Getting WMO Id from &
            &area name failed: '",trim(areaname),"'"
    endselect
  end function getWMOIDfromAreaName

  !> 
  !! Function to get area name from WMOID 
  !! @param wmoid WMO ID
  !! @todo Create a dictionary and combine with getWMOIDfromAreaName 
  !! @return area name
  !<
  function getAreaNameFromWMOID(wmoid,status)
    integer(kind=kindOfInt),intent(in)::wmoid
    integer,intent(out)::status    !< return value
    character(len=255)     ::getAreaNameFromWMOID
    character(len=32),parameter::subname = "getAreaNameFromWMOID"

    status = STATUSOK
    getAreaNameFromWMOID=cmiss

    select case(wmoid)
       ! *** NORWAY ***
    case(01405)
       getAreaNameFromWMOID="nobml"
    case(01042)
       getAreaNameFromWMOID="nohas"
    case(01438)
       getAreaNameFromWMOID="nohgb"
    case(01499)
       getAreaNameFromWMOID="noosl"
    case(01247)
       getAreaNameFromWMOID="norsa"
    case(01104)
       getAreaNameFromWMOID="norst"
    case(01018)
       getAreaNameFromWMOID="noand"
    case(01206)
       getAreaNameFromWMOID="nosta"
    case(01498)
       getAreaNameFromWMOID="nohur"
    case(02032)
       getAreaNameFromWMOID="sekir"! Kiruna      
    case(02092)
       getAreaNameFromWMOID="selul"! Luleå       
    case(02200)
       getAreaNameFromWMOID="seosu"! Östersund   
    case(02262)
       getAreaNameFromWMOID="seovi"! Örnsköldsvik
    case(02334)
       getAreaNameFromWMOID="sehud"! Hudiksvall  
    case(02430)
       getAreaNameFromWMOID="selek"! Leksand     
    case(02451)
       getAreaNameFromWMOID="searl"! Arlanda     
    case(02588)
       getAreaNameFromWMOID="sease"! Ase         
    case(02570)
       getAreaNameFromWMOID="sevil"! Vilebo      
    case(02600)
       getAreaNameFromWMOID="sevar"! Vara        
    case(02606)
       getAreaNameFromWMOID="seang"! Ängelholm   
    case(02666)
       getAreaNameFromWMOID="sekkr"! Karlskrona  
    case(02975) 
       getAreaNameFromWMOID="fivan"! 
    case(02941) 
       getAreaNameFromWMOID="fiika"! 
    case(02954) 
       getAreaNameFromWMOID="fianj"! 
    case(02918) 
       getAreaNameFromWMOID="fikuo"! 
    case(02933) 
       getAreaNameFromWMOID="fikor"! 
    case(02870) 
       getAreaNameFromWMOID="fiuta"! 
    case(02840)
       getAreaNameFromWMOID="filuo"! 
    case(02925)
       getAreaNameFromWMOID="fivim"! 
    case(12374)
       getAreaNameFromWMOID="plleg"
    case(12514)
       getAreaNameFromWMOID="plram"! Ramza
    case(12544)
       getAreaNameFromWMOID="plpas"
    case(12579)
       getAreaNameFromWMOID="plrze"! Rzeszow
    case(12331)
       getAreaNameFromWMOID="plpoz"
    case(12220)
       getAreaNameFromWMOID="plswi"
    case(12151)
       getAreaNameFromWMOID="plgda"
    case(12568)
       getAreaNameFromWMOID="plbrz"! Brzuchania
    case(11812) 
       getAreaNameFromWMOID="skjav"! Maly Javornik
    case(11958) 
       getAreaNameFromWMOID="skkoj"! Kojsova Hola
    case(14024) 
       getAreaNameFromWMOID="silis"
    case(11718) 
       getAreaNameFromWMOID="czska"! Skalky
    case(11480) 
       getAreaNameFromWMOID="czbrd"
    case(26422)
       getAreaNameFromWMOID="lvrix"
    case(06260)
       getAreaNameFromWMOID="nldbl"
    case(06234)
       getAreaNameFromWMOID="nldhl"
    case(12843)
       getAreaNameFromWMOID="hubud"
    case(12892)
       getAreaNameFromWMOID="hunap"
    case(12921)
       getAreaNameFromWMOID="hupog"
    case(16821)
       getAreaNameFromWMOID="grimi"
    case(16682)
       getAreaNameFromWMOID="grand"
    case(16648)
       getAreaNameFromWMOID="grlar"
    case(16622)
       getAreaNameFromWMOID="grthe"
    case(16822)
       getAreaNameFromWMOID="graig"
    case(16823)
       getAreaNameFromWMOID="grakt"
    case(16824)
       getAreaNameFromWMOID="grxri"
    case(16825)
       getAreaNameFromWMOID="grast"
    case(10204)
       getAreaNameFromWMOID="deemd"
    case(10147)
       getAreaNameFromWMOID="deham"
    case(10169)
       getAreaNameFromWMOID="deros"
    case(10338)
       getAreaNameFromWMOID="dehan"
    case(10384)
       getAreaNameFromWMOID="debln"
    case(10410)
       getAreaNameFromWMOID="deess"
    case(10440)
       getAreaNameFromWMOID="defld"
    case(10356)
       getAreaNameFromWMOID="deumd"
    case(10629)
       getAreaNameFromWMOID="xxx  "
    case(10557)
       getAreaNameFromWMOID="deneu"
    case(10488)
       getAreaNameFromWMOID="dedrs"
    case(10605)
       getAreaNameFromWMOID="denhb"
    case(10832)
       getAreaNameFromWMOID="detur"
    case(10780)
       getAreaNameFromWMOID="deeis"
    case(10908)
       getAreaNameFromWMOID="deflg"
    case(10871)
       getAreaNameFromWMOID="demuc"
    case(07510)
       getAreaNameFromWMOID="frbor"
    case(07255)
       getAreaNameFromWMOID="frbou"
    case(07436)
       getAreaNameFromWMOID="frgre"
    case(07129)
       getAreaNameFromWMOID="frcae"
    case(07182)
       getAreaNameFromWMOID="frnan"
    case(07658)
       getAreaNameFromWMOID="frnim"
    case(07629)
       getAreaNameFromWMOID="frtou"
    case(07145)
       getAreaNameFromWMOID="frtra"
    case(07167)
       getAreaNameFromWMOID="frtro"
    case(07461)
       getAreaNameFromWMOID="frlep"
    case(07223)
       getAreaNameFromWMOID="frtre"
    case(07569)
       getAreaNameFromWMOID="frbol"
    case(07108)
       getAreaNameFromWMOID="frpla"
    case(07745)
       getAreaNameFromWMOID="fropo"
    case(07381)
       getAreaNameFromWMOID="frniz"
    case(07671)
       getAreaNameFromWMOID="frcol"
    case(07774)
       getAreaNameFromWMOID="frale"
    case(07637)
       getAreaNameFromWMOID="frmcl"
    case(07083)
       getAreaNameFromWMOID="frave"
    case(07336)
       getAreaNameFromWMOID="frche"
    case(07274)
       getAreaNameFromWMOID="frbla"
    case(07606)
       getAreaNameFromWMOID="frmom"
!!$    case(00000)
!!$       getAreaNameFromWMOID="dkrom"
!!$    case(00000)
!!$       getAreaNameFromWMOID="dksin"
!!$    case(00000)
!!$       getAreaNameFromWMOID="dkbor"
!!$    case(00000)
       getAreaNameFromWMOID="dkvir"
    case(06451)
       getAreaNameFromWMOID="bezav"
    case(06477)
       getAreaNameFromWMOID="bewid"
    case(11038)
       getAreaNameFromWMOID="atrau"
    case(11052)
       getAreaNameFromWMOID="atfel"
    case(11126)
       getAreaNameFromWMOID="atpat"
    case(11164)
       getAreaNameFromWMOID="atzir"
    case(11124)
       getAreaNameFromWMOID="atval"
    case(26038)
       getAreaNameFromWMOID="eehar"
    case(26232)
       getAreaNameFromWMOID="eesyr"
    !case() getAreaNameFromWMOID=""! 
    case default
       if(cpwverbosity>=DEBUG)write(COUT,*) modname,subname, &
            &"Warning: Getting area name from&
            & WMO Id failed: ",wmoid, "(Please improve&
            & conrad_proradxml_workarounds.F90)"
       status=WARNGENERAL
    endselect
  end function getAreaNameFromWMOID

  !> 
  !! A hack to make sure mean_freq and beamwidth is set, even
  !! if it is missing from the prorad types. Use WMOID to set values
  !! from static list
  !! @param conrad Conrad Cartesian product
  !! 
  !<  
  subroutine ensureEssentialsCart(conrad,status)
    implicit none
    type(conrad_cartesian_meta),intent(inout) ::conrad
    character(len=24),parameter::subname = "ensureEssentialsCart"
    integer,intent(out)::status    !< return value

    integer::islice    
    status = STATUSOK

    if(cpwverbosity>=WARN)write(COUT,*) modname,subname,&
         & "Warning: Setting beamwidth and/or mean_freq based on&
         & static table"
    
    ! @warning Using beamwidth of 1.0 degree for all Norwegian
    ! radars. This value is used in the doppler simulator in
    ! Harmonie.
    
    ! Based on http://radar1/proddok/doku.php?id=rad per 2011-08-01 (MartinG)
    do islice=1,conrad%cartesian%n_of_slices
       select case(conrad%radarinfo%wmoid)
       case(01405)!nobml
          call ensureVal(conrad%cartesian%slices(islice)%mean_freq,5640000000._kindOfReal)
          call ensureVal(conrad%cartesian%slices(islice)%beamwidth,1.0_kindOfReal)
       case(01042)!nohas
          call ensureVal(conrad%cartesian%slices(islice)%mean_freq,5640000000._kindOfReal)
          call ensureVal(conrad%cartesian%slices(islice)%beamwidth,1.0_kindOfReal)
       case(01438)!nohgb
          call ensureVal(conrad%cartesian%slices(islice)%mean_freq,5640000000._kindOfReal)
          call ensureVal(conrad%cartesian%slices(islice)%beamwidth,1.0_kindOfReal)
       case(01499)!noosl (hagahogget)
          call ensureVal(conrad%cartesian%slices(islice)%mean_freq,5620000000._kindOfReal)
          call ensureVal(conrad%cartesian%slices(islice)%beamwidth,1.0_kindOfReal)
       case(01247)!norsa
          call ensureVal(conrad%cartesian%slices(islice)%mean_freq,5640000000._kindOfReal)
          call ensureVal(conrad%cartesian%slices(islice)%beamwidth,1.0_kindOfReal)
       case(01104)!norst
          call ensureVal(conrad%cartesian%slices(islice)%mean_freq,5640000000._kindOfReal)
          call ensureVal(conrad%cartesian%slices(islice)%beamwidth,1.0_kindOfReal)
       case(01018)!noand
          call ensureVal(conrad%cartesian%slices(islice)%mean_freq,5620000000._kindOfReal)
          call ensureVal(conrad%cartesian%slices(islice)%beamwidth,1.0_kindOfReal)
       case(01206)!nosta
          call ensureVal(conrad%cartesian%slices(islice)%mean_freq,5620000000._kindOfReal)
          call ensureVal(conrad%cartesian%slices(islice)%beamwidth,1.0_kindOfReal)
       case(01498)!nohur
          call ensureVal(conrad%cartesian%slices(islice)%mean_freq,5620000000._kindOfReal)
          call ensureVal(conrad%cartesian%slices(islice)%beamwidth,1.0_kindOfReal)
       case default
          if(cpwverbosity>=CRITICAL)write(CERR,*) modname,subname, &
               &"Error: WMOID not set."
          status = ERRSANITYCHECK
          return
       endselect
    enddo
  end subroutine ensureEssentialsCart

  !> 
  !! A hack to make sure mean_freq and beamwidth is set, even
  !! if it is missing from the prorad types. Use WMOID to set values
  !! from static list
  !! @param conrad Conrad polar product
  !! 
  !<  
  subroutine ensureEssentialsPolar(conrad,status)
    implicit none
    type(conrad_polar_meta),intent(inout) ::conrad
    character(len=24),parameter::subname = "ensureEssentialsPolar"
    integer,intent(out)::status    !< return value

    integer::islice    

    status = STATUSOK
    if(cpwverbosity>=WARN)write(COUT,*) modname,subname,&
         & "Warning: Setting beamwidth and/or mean_freq based on&
         & static table"
    
    ! @warning Using beamwidth of 1.0 degree for all Norwegian
    ! radars. This value is used in the doppler simulator in
    ! Harmonie.
    
    ! Based on http://radar1/proddok/doku.php?id=rad per 2011-08-01 (MartinG)
    do islice=1,conrad%polar%n_of_slices
       select case(conrad%radarinfo%wmoid)
       case(01405)!nobml
          call ensureVal(conrad%polar%slices(islice)%mean_freq,5640000000._kindOfReal)
          call ensureVal(conrad%polar%slices(islice)%beamwidth,1.0_kindOfReal)
       case(01042)!nohas
          call ensureVal(conrad%polar%slices(islice)%mean_freq,5640000000._kindOfReal)
          call ensureVal(conrad%polar%slices(islice)%beamwidth,1.0_kindOfReal)
       case(01438)!nohgb
          call ensureVal(conrad%polar%slices(islice)%mean_freq,5640000000._kindOfReal)
          call ensureVal(conrad%polar%slices(islice)%beamwidth,1.0_kindOfReal)
       case(01499)!noosl (hagahogget)
          call ensureVal(conrad%polar%slices(islice)%mean_freq,5620000000._kindOfReal)
          call ensureVal(conrad%polar%slices(islice)%beamwidth,1.0_kindOfReal)
       case(01247)!norsa
          call ensureVal(conrad%polar%slices(islice)%mean_freq,5640000000._kindOfReal)
          call ensureVal(conrad%polar%slices(islice)%beamwidth,1.0_kindOfReal)
       case(01104)!norst
          call ensureVal(conrad%polar%slices(islice)%mean_freq,5640000000._kindOfReal)
          call ensureVal(conrad%polar%slices(islice)%beamwidth,1.0_kindOfReal)
       case(01018)!noand
          call ensureVal(conrad%polar%slices(islice)%mean_freq,5620000000._kindOfReal)
          call ensureVal(conrad%polar%slices(islice)%beamwidth,1.0_kindOfReal)
       case(01206)!nosta
          call ensureVal(conrad%polar%slices(islice)%mean_freq,5620000000._kindOfReal)
          call ensureVal(conrad%polar%slices(islice)%beamwidth,1.0_kindOfReal)
       case(01498)!nohur
          call ensureVal(conrad%polar%slices(islice)%mean_freq,5620000000._kindOfReal)
          call ensureVal(conrad%polar%slices(islice)%beamwidth,1.0_kindOfReal)
          ! Some values from Slovakian and Czeck radars, based on
          ! email from Michal Nestiak 2012-05-04.
       case(11812)!SHMU - Maly Javornik
          call ensureVal(conrad%polar%slices(islice)%beamwidth,1.0_kindOfReal)
       case(11958)!SHMU - Kojsova Hola
          call ensureVal(conrad%polar%slices(islice)%beamwidth,1.0_kindOfReal)
       case(11718)!CHMU - Skalky
          call ensureVal(conrad%polar%slices(islice)%beamwidth,0.8_kindOfReal)
       case default
          if(cpwverbosity>=CRITICAL)write(CWRN,*) modname,subname,&
               &"Error: WMOID not recognized: ",conrad%radarinfo%wmoid
          if(cpwverbosity>=CRITICAL)write(CWRN,*) modname,subname,&
               &"Moving on without setting proper values for mean_freq"
          status = WARNSANITYCHECK
          return
       endselect
    enddo
  end subroutine ensureEssentialsPolar
  
  !> 
  !! Routine to var to newval if var initially is rmiss.
  !! @param var 
  !! @param newval 
  !! 
  !<
  subroutine ensureValReal(var,newval)
    implicit none
    real(kind=kindOfReal),intent(inout)::var
    real(kind=kindOfReal),intent(in)::newval
    !character(len=24),parameter::subname = "ensureValReal"

    if(var == rmiss) var=newval
    return
  end subroutine ensureValReal


!!$  !> 
!!$  !! Interface to call correct subroutine depending on data type
!!$  !! ('vr' or 'dbz').
!!$  !! @param prorad array of prorad cartesian product
!!$  !! @param conrad conrad product (slices within typedef)
!!$  !! @param iret return value, 0: OK
!!$  !! @sa proradCartZ2conradCartZ,proradCartVr2conradCartVr
!!$  !<
!!$  subroutine proradCart2conradCart(prorad,conrad,status)
!!$    type(prorad_radarprod_meta_st),intent(in) ::prorad(:)
!!$    type(conrad_cartesian_meta),intent(out) ::conrad
!!$    integer,optional,intent(out)::status    !< return value
!!$
!!$    character(len=24),parameter::subname = "proradCart2conradCart"
!!$    integer::iret
!!$
!!$    iret = STATUSOK
!!$    select case(prorad(1)%cartesian_st%datatype)
!!$       case("vr")
!!$          call proradCartVr2conradCartVr(prorad,conrad,iret)
!!$          if(present(status)) status = iret
!!$       case("dbz")
!!$          call proradCartZ2conradCartZ(prorad,conrad,iret)
!!$          if(present(status)) status = iret
!!$       case default
!!$          if(cpwverbosity>=CRITICAL) write(CERR,*) modname,subname,&
!!$               &"Unknown datatype: ",&
!!$               &trim(prorad(1)%cartesian_st%datatype)
!!$          if(present(status)) then
!!$             status = ERRUNKNOWNDATATYPE
!!$             return
!!$          else
!!$             stop
!!$          endif
!!$       endselect
!!$       return
!!$  end subroutine proradCart2conradCart

end module conrad_proradxml_workarounds
