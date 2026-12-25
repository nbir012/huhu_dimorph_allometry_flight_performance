These are data files saved by the Arduino FlightMill. A ".TXT" file is created when the Arduino powers up. The file is originally named DATA.TXT; however, I renamed the file to the date when the trial began. These files are saved as CSVs before loading into R. The files do not have a header.

Data are recorded each time the hall effect sensor on a mill is triggered. Each file contains the following information separated by commas:

Column 1 = the id of the mill "1, 2, 3, 4, 5, 6"
Column 2 = unix time: seconds since Unix Epoch on January 1st, 1970 at UTC. From the onboard clock of Arduino
Column 3 = date time "YYYY-MM-DDTHH:MM:SS". From the real-time clock module.

Example:
6, 1637707040, 2021-11-23T22:37:20
3, 1637707040, 2021-11-23T22:37:20
1, 1637707040, 2021-11-23T22:37:20
6, 1637707040, 2021-11-23T22:37:20

### Data corrections

The data file for the 31 January 2022 trial (beetles 115–120) was originally saved as `20220201.csv`, the date the logger file was retrieved rather than the date the trial began. It has been renamed `20220131.csv` (December 2026) so that it matches the metadata. In the originally archived version these beetles were not matched to their flight records. The file's contents are unchanged; its first record is 2022-01-31 22:48:23. The original file is kept as `20220201_v1.csv` in `data/raw/superseded/` for reference; it is not included in the GitHub repository.

The start times (`timeStart`) of the 2 and 3 February 2022 trials (beetles 49 and 121–131) were corrected in `huhuFlightMillMetaData.csv` (December 2026): 1135 is now 2335 and 1159 is now 2359. The first records in these files are 2022-02-03 00:00:33 and 2022-02-04 00:43:57. Start times are not used in the analysis.

Three files accounting for 4 nights were corrupted and unable to be retrieved. These are saved in a zip file in `data/raw/corrupted/` for posterity; it is not included in the GitHub repository.