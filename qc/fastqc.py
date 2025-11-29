import csv

def filtering(fastqccsv):
    '''

    this script filters a csv file on the temperature, time, and treatment that the user sets

    :param fastqccsv: a csv file that contains the columns with the names time, temperature and treatment
    :return: returns a list of strings (of id_names) that are filtered on the users values
    '''
    with open(fastqccsv) as f:
        csv_reader = csv.DictReader(f)
        header = csv_reader.fieldnames # define header

        needed = ['treatment', 'time', 'temp']
        for col in needed:
            if col not in header:
                print( f" column {col} is missing")

        id_column = header[0]

        treatment_value = input("Treatment: ").strip().lower()
        time_value = input("Time: ").strip().lower()
        temp_value = input("Temperature: ").strip().lower()

        # reset file so it reads from the top again
        f.seek(0)
        reader = csv.DictReader(f)

        matches = []
        found = False

        for row in reader:
            tr = row["treatment"].strip().lower()
            ti = row["time"].strip().lower()
            tp = row["temp"].strip().lower()

            if tr == treatment_value and ti == time_value and tp == temp_value:
                matches.append(row[id_column])
                found = True

        if not found:
            print("No matches.")

    print(matches)
    return matches







