CMAKE_MINIMUM_REQUIRED (VERSION 3.19 FATAL_ERROR)

PROJECT(cosmicRate)
#list(APPEND CMAKE_PREFIX_PATH "/opt/homebrew/Cellar/root/6.36.02")
FIND_PACKAGE(ROOT REQUIRED COMPONENTS RIO ROOTDataFrame ROOTVecOps)
FIND_PACKAGE(CLHEP REQUIRED)
#FIND_PACKAGE(TBB REQUIRED)


FIND_PACKAGE(nlohmann_json 3.6.1 REQUIRED)

ADD_LIBRARY(cosmicRate SHARED)
TARGET_SOURCES(cosmicRate PRIVATE
  Defines.cc
  EventWide.cc
#  EventWide_Plane.cc
#  EventWideTruthPDG.cc
#  EventWideTrackPID.cc
#  EventWideTruthPDG_Plane.cc
#  EventWide_unprocessed.cc
)

ROOT_GENERATE_DICTIONARY(cosmicRateDict
    # List all headers with classes you want in the dictionary
    TrackEvent.hh
    # Add more headers as needed
    LINKDEF LinkDef.h
)



TARGET_SOURCES(cosmicRate PRIVATE ${CMAKE_CURRENT_BINARY_DIR}/cosmicRateDict.cxx)

#define _GLIBCXX_USE_CXX11_ABI 0


TARGET_INCLUDE_DIRECTORIES(cosmicRate PRIVATE ${ROOT_INCLUDE_DIRS} ${CMAKE_CURRENT_SOURCE_DIR} src)
TARGET_LINK_LIBRARIES(cosmicRate PRIVATE nlohmann_json::nlohmann_json CLHEP::Vector ${ROOT_LIBRARIES})
#target_link_libraries(cosmicRate PRIVATE TBB::tbb)

#crvModuleInefficiencies


#ADD_EXECUTABLE(crvRates)
#TARGET_SOURCES(crvRates PRIVATE crvRates.cc)
#TARGET_LINK_LIBRARIES(crvRates cosmicRate ${ROOT_LIBRARIES} ROOT::ROOTDataFrame)
#TARGET_INCLUDE_DIRECTORIES(crvRates PRIVATE ${ROOT_INCLUDE_DIRS})

#ADD_EXECUTABLE(crvRatesNewDef)
#TARGET_SOURCES(crvRatesNewDef PRIVATE crvRatesNewDef.cc)
#TARGET_LINK_LIBRARIES(crvRatesNewDef cosmicRate ${ROOT_LIBRARIES} ROOT::ROOTDataFrame)
#TARGET_INCLUDE_DIRECTORIES(crvRatesNewDef PRIVATE ${ROOT_INCLUDE_DIRS})

#ADD_EXECUTABLE(crvModuleInefficiencies)
#TARGET_SOURCES(crvModuleInefficiencies PRIVATE crvModuleInefficiencies.cc)
#TARGET_LINK_LIBRARIES(crvModuleInefficiencies cosmicRate ${ROOT_LIBRARIES} ROOT::ROOTDataFrame)
#TARGET_INCLUDE_DIRECTORIES(crvModuleInefficiencies PRIVATE ${ROOT_INCLUDE_DIRS})



ADD_EXECUTABLE(truthPDGEventWide_all)
TARGET_SOURCES(truthPDGEventWide_all PRIVATE truthPDGEventWide_all.cc)
TARGET_LINK_LIBRARIES(truthPDGEventWide_all cosmicRate ${ROOT_LIBRARIES} ROOT::ROOTDataFrame)
TARGET_INCLUDE_DIRECTORIES(truthPDGEventWide_all PRIVATE ${ROOT_INCLUDE_DIRS})

