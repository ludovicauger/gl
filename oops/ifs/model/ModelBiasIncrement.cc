/*
* Copyright 2011 ECMWF
* 
* This software was developed at ECMWF for evaluation
* and may be used for academic and research purposes only.
* The software is provided as is without any warranty.
* 
* This software can be used, copied and modified but not
* redistributed or sold. This notice must be reproduced
* on each copy made.
*/

#include "model/ModelBiasIncrement.h"

#include <iostream>
#include <string>

namespace ifs {
std::ostream & operator<<(std::ostream & outs, const ModelBiasIncrement &) {return outs;}
}  // namespace ifs
