#include <iostream>
#include <limits>
#include <float.h>
#include <string.h>

#include "RadarClasses.h"
//***************************************************************************//
//    *** Source code. *** 
//---------------------------------------------------------------------------//
#include "insert/RadarSweepGeometry.cpp.h"
#include "insert/RadarDataType.cpp.h"
#include "insert/RadarData.cpp.h"
#include "insert/RadarSweep.cpp.h"
#include "insert/RadarVolScan.cpp.h"
#include "insert/RadarDataOutput.cpp.h"
#include "insert/clssHorizontalProjection.cpp.h"
#include "insert/clssGnuPlot.cpp.h"
#include "insert/clssConrad.cpp.h"
//***************************************************************************//
//    *** Explicit instantiation of classe templates. *** //
//---------------------------------------------------------------------------//
template class  clssRadarDataType<char>;
template class  clssRadarDataType<unsigned char>;
template class  clssRadarDataType< short>;
template class  clssRadarDataType<unsigned  short>;
template class  clssRadarDataType< int>;
template class  clssRadarDataType<unsigned  int>;
template class  clssRadarDataType< long>;
template class  clssRadarDataType<unsigned  long>;
template class  clssRadarDataType< float>;
template class  clssRadarDataType< double>;
template class  clssRadarDataType<long  double>;
//---------------------------------------------------------------------------//
template class  clssRadarData<char>;
template class  clssRadarData<unsigned char>;
template class  clssRadarData< short>;
template class  clssRadarData<unsigned  short>;
template class  clssRadarData< int>;
template class  clssRadarData<unsigned  int>;
template class  clssRadarData< long>;
template class  clssRadarData<unsigned  long>;
template class  clssRadarData< float>;
template class  clssRadarData< double>;
template class  clssRadarData<long  double>;
//---------------------------------------------------------------------------//
template class  clssRadarSweep<char>;
template class  clssRadarSweep<unsigned char>;
template class  clssRadarSweep< short>;
template class  clssRadarSweep<unsigned  short>;
template class  clssRadarSweep< int>;
template class  clssRadarSweep<unsigned  int>;
template class  clssRadarSweep< long>;
template class  clssRadarSweep<unsigned  long>;
template class  clssRadarSweep< float>;
template class  clssRadarSweep< double>;
template class  clssRadarSweep<long  double>;
//---------------------------------------------------------------------------//
template class  clssRadarVolScan<char>;
template class  clssRadarVolScan<unsigned char>;
template class  clssRadarVolScan< short>;
template class  clssRadarVolScan<unsigned  short>;
template class  clssRadarVolScan< int>;
template class  clssRadarVolScan<unsigned  int>;
template class  clssRadarVolScan< long>;
template class  clssRadarVolScan<unsigned  long>;
template class  clssRadarVolScan< float>;
template class  clssRadarVolScan< double>;
template class  clssRadarVolScan<long  double>;
//---------------------------------------------------------------------------//
template class  clssRadarDataOutput<char>;
template class  clssRadarDataOutput<unsigned char>;
template class  clssRadarDataOutput< short>;
template class  clssRadarDataOutput<unsigned  short>;
template class  clssRadarDataOutput< int>;
template class  clssRadarDataOutput<unsigned  int>;
template class  clssRadarDataOutput< long>;
template class  clssRadarDataOutput<unsigned  long>;
template class  clssRadarDataOutput< float>;
template class  clssRadarDataOutput< double>;
template class  clssRadarDataOutput<long  double>;
//---------------------------------------------------------------------------//
template class  clssHorizontalProjection<char>;
template class  clssHorizontalProjection<unsigned char>;
template class  clssHorizontalProjection< short>;
template class  clssHorizontalProjection<unsigned  short>;
template class  clssHorizontalProjection< int>;
template class  clssHorizontalProjection<unsigned  int>;
template class  clssHorizontalProjection< long>;
template class  clssHorizontalProjection<unsigned  long>;
template class  clssHorizontalProjection< float>;
template class  clssHorizontalProjection< double>;
template class  clssHorizontalProjection<long  double>;
//---------------------------------------------------------------------------//
template class  clssGnuPlot<char>;
template class  clssGnuPlot<unsigned char>;
template class  clssGnuPlot< short>;
template class  clssGnuPlot<unsigned  short>;
template class  clssGnuPlot< int>;
template class  clssGnuPlot<unsigned  int>;
template class  clssGnuPlot< long>;
template class  clssGnuPlot<unsigned  long>;
template class  clssGnuPlot< float>;
template class  clssGnuPlot< double>;
template class  clssGnuPlot<long  double>;
//---------------------------------------------------------------------------//
template class  clssConrad<char>;
template class  clssConrad<unsigned char>;
template class  clssConrad< short>;
template class  clssConrad<unsigned  short>;
template class  clssConrad< int>;
template class  clssConrad<unsigned  int>;
template class  clssConrad< long>;
template class  clssConrad<unsigned  long>;
template class  clssConrad< float>;
template class  clssConrad< double>;
template class  clssConrad<long  double>;
//---------------------------------------------------------------------------//

