message(STATUS "Creating build system for tessellator-core")

add_library(tessellator-core
    "Collapser.cpp"
    "Compressor.cpp"
    "Slicer.cpp"
    "Snapper.cpp"
    "Smoother.cpp"
    "SmootherTools.cpp"
    "Staircaser.cpp"
    "EmbeddedElementBuilder.cpp"
    "VolumeFiller.cpp"
    "VolumeShellExtractor.cpp"
)

target_link_libraries(tessellator-core 
    tessellator-utils)

if(TESSELLATOR_ENABLE_OPENMP AND OpenMP_CXX_FOUND)
    target_link_libraries(tessellator-core OpenMP::OpenMP_CXX)
endif()
