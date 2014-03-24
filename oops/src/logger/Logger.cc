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

#include "logger/Logger.h"

#include <stdio.h>

#include <iostream>
#include <sstream>
#include <string>

#include <boost/foreach.hpp>

namespace logger {

//------------------------------------------------------------------------------

// Initialize static members.

// Note: selected_ is reset by setLogging early in the execution.
bool  Logger::selected_[] = {
  false,  // Trace
  false,  // Debug
  false,  // Configs
  false,  // Statistics
  true,   // Info
  false,  // Test
  true,   // Warning
  true,   // Error
  true,   // Fatal
};

const std::string Logger::CategoryNames_[] = {
  "Trace",
  "Debug",
  "Configs",
  "Stats",
  "Info",
  "Test",
  "Warning",
  "Error",
  "Fatal"
};

//------------------------------------------------------------------------------

Logger::~Logger() {
  std::string line;
  BOOST_FOREACH(Category & cat, msgCategory_) {
    std::stringstream sss(os_.str());
    while (std::getline(sss, line, '\n')) {
      if (line != "") {
        std::cout.width(8);
        std::cout << std::left << CategoryNames_[cat] << " : " << line << std::endl;
      }
    }
    if (cat <= Debug) { std::cout.flush(); }
  }
}

//------------------------------------------------------------------------------

std::stringstream & Logger::get(Category cat) {
  msgCategory_.push_back(cat);
  return os_;
}

//------------------------------------------------------------------------------

std::stringstream & Logger::get(Category cat, Category dog) {
  if (logger::Logger::selected(cat)) {msgCategory_.push_back(cat);}
  if (logger::Logger::selected(dog)) {msgCategory_.push_back(dog);}
  return os_;
}

//------------------------------------------------------------------------------

void Logger::disableAll() {
  for (int i = 0; i < static_cast<int>(MAX); ++i) {
    selected_[i]=false;
  }
}

//------------------------------------------------------------------------------

bool Logger::lookup(const std::string& str, Category& cat) {
  bool found = false;
  for (int i = 0; i < static_cast<int>(MAX); ++i) {
    if (str == CategoryNames_[i]) {
      cat = Category(i);
      found = true;
      break;
    }
  }
  return found;
}


//------------------------------------------------------------------------------

}  // namespace logger
