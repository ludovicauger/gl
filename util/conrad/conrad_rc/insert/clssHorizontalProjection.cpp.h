
/*
template < class T >
clssHorizontalProjection<T>::clssHorizontalProjection()
{
    this->__volscn = NULL;
    this->__nx= 0;  
    this->__ny= 0;
}
*/
//---------------------------------------------------------------------------//
template < class T >
clssHorizontalProjection<T>::clssHorizontalProjection(int nx, int ny)
{
    this->__volscn = NULL;
    this->__nx= nx;  
    this->__ny= ny;
}
//---------------------------------------------------------------------------//
template < class T >
clssRadarVolScan<T>& clssHorizontalProjection<T>::operator=( clssRadarVolScan<char> &vos)
#include "HorProj_VolScan.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
 clssRadarVolScan<T>& clssHorizontalProjection<T>::operator=( clssRadarVolScan<unsigned char>&vos)

#include "HorProj_VolScan.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
 clssRadarVolScan<T>& clssHorizontalProjection<T>::operator=( clssRadarVolScan< short>&vos)

#include "HorProj_VolScan.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
 clssRadarVolScan<T>& clssHorizontalProjection<T>::operator=(clssRadarVolScan<unsigned  short>&vos)

#include "HorProj_VolScan.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
 clssRadarVolScan<T>& clssHorizontalProjection<T>::operator=( clssRadarVolScan< int>&vos)

#include "HorProj_VolScan.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
 clssRadarVolScan<T>& clssHorizontalProjection<T>::operator=( clssRadarVolScan<unsigned  int>&vos)

#include "HorProj_VolScan.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
 clssRadarVolScan<T>& clssHorizontalProjection<T>::operator=( clssRadarVolScan< long>&vos)

#include "HorProj_VolScan.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
 clssRadarVolScan<T>& clssHorizontalProjection<T>::operator=( clssRadarVolScan<unsigned  long>&vos)

#include "HorProj_VolScan.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
 clssRadarVolScan<T>& clssHorizontalProjection<T>::operator=( clssRadarVolScan< float>&vos)

#include "HorProj_VolScan.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
 clssRadarVolScan<T>& clssHorizontalProjection<T>::operator=( clssRadarVolScan< double>&vos)

#include "HorProj_VolScan.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
clssRadarVolScan<T>& clssHorizontalProjection<T>::operator=( clssRadarVolScan<long double>&vos)

#include "HorProj_VolScan.cpp.h"
//---------------------------------------------------------------------------//
