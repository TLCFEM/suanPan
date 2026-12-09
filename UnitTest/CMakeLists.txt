file(GLOB UNIT_TEST_SRC "Test*.cpp")

target_sources(${PROJECT_NAME} PRIVATE ${UNIT_TEST_SRC})
