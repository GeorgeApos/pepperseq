import csv

import pandas as pd


def filtering(fastqccsv):
    '''

    this script filters a csv file on the temperature, time, and treatment that the user sets

    :param fastqccsv: a csv file that contains the columns with the names time, temperature and treatment
    :return: returns a list of strings (of id_names) that are filtered on the users values
    '''
    with open(fastqccsv) as f:
        csv_reader = csv.DictReader(f)
        header = csv_reader.fieldnames # define header

        needed = ['Sample Name', 'time', 'temp']
        for col in needed:
            if col not in header:
                print( f" column {col} is missing")

        id_column = header[0]

        treatment_value = input("Treatment: ").strip().lower()
        time_value = input("Time(Press enter for all times):").strip().lower()
        temp_value = input("Temperature(Press enter for all temperatures):").strip().lower()


        # reset file so it reads from the top again
        f.seek(0)
        reader = csv.DictReader(f)

        matches = []

        treatment_ok = ""

        for row in reader: # specify which rows we want to filter on
            found = False
            tr = row["Sample Name"].strip().lower()
            ti = row["time"].strip().lower()
            tp = row["temp"].strip().lower()

            if "mock" in tr:
                mock_treatment = "mock"
                mock_time = ti
                mock_temp = tp

                if mock_treatment and mock_time and mock_temp:
                    matches.append((row[id_column], mock_treatment, mock_temp, mock_time))
                    found  = True

            if treatment_value in tr: # if inputted treatment value is within the row assign to new value
                treatment_ok = treatment_value
                time_ok = (time_value == "" or ti == time_value)
                temp_ok = (temp_value == "" or tp == temp_value)

                if treatment_ok and time_ok and temp_ok:
                    matches.append((row[id_column], treatment_ok, tp, ti))
                    found = True

        if not found:
            print("No matches.")

    df = pd.DataFrame(
        matches,
        columns=["sample_id", "treatment", "temperature", "time"]
    )

    df.to_csv("samples.csv", sep="\t", index=False)


    return matches

filtering("GSE132824.csv")









