### the directory name
set(directory include/OpenMS/FORMAT/DATAACCESS)

### list all header files of the directory here
set(sources_list_h
  MSChromatogramParquetConsumer.h
  MSDataAggregatingConsumer.h
  MSDataCachedConsumer.h
  MSDataChainingConsumer.h
  MSDataStoringConsumer.h
  MSDataSqlConsumer.h
  MSDataTransformingConsumer.h
  MSDataWritingConsumer.h
  MobilogramParquetConsumer.h
  NoopMSDataConsumer.h
  S3InputSource.h
  SiriusFragmentAnnotation.h
  SwathFileConsumer.h
  XIPMParquetConsumer.h
)

### add path to the filenames
set(sources_h)
foreach(i ${sources_list_h})
	list(APPEND sources_h ${directory}/${i})
endforeach(i)

### source group definition
source_group("Header Files\\OpenMS\\FORMAT\\DATAACCESS" FILES ${sources_h})

set(OpenMS_sources_h ${OpenMS_sources_h} ${sources_h})

### HTTPInputSource.h is an internal byte source (like FORMAT/CompressedInputSource.h): a private header, for XMLFile
### and IndexedMzMLDecoder in libOpenMS. S3InputSource.h is public for S3InputSource::finalize(), which programs that read
### S3 URIs call on Windows (TOPPBase, pyOpenMS).
source_group("Header Files\\OpenMS\\FORMAT\\DATAACCESS" FILES ${directory}/HTTPInputSource.h)
set(OpenMS_private_headers ${OpenMS_private_headers} ${directory}/HTTPInputSource.h)
