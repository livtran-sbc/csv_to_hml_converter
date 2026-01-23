import numpy as np
import pandas as pd
import xml.etree.ElementTree as ET
import argparse

from lxml import etree

class CSVtoHMLConverter:

    def __init__(self, input_csv, reporting_center):
        self.input_csv = input_csv
        self.reporting_center = reporting_center
        self.typing_methods_dict = {
            'NGS': 'sbt-ngs',
            'SSO': 'sbt-sso',
            'RT-PCR': 'ssp'
        }

    # main wrapper function
    def convert_csv_to_hml(self):

        try:
            # expected format for input csv files can be found at 'input_csv_formatting.xlsx'
            geno_df = pd.read_csv(self.input_csv)
            self.check_missing_columns(geno_df)
            self.check_missing_rows(geno_df)
            geno_df = self.modify_typing_method(geno_df)

                                        ### XML ROOT ###
            hml_ns = 'http://schemas.nmdp.org/spec/hml/1.0.3'
            root_dict = {
                'xmlns': hml_ns,
                'xmlns:hml': hml_ns,
                'xmlns:xs': 'http://www.w3.org/2001/XMLSchema',
                'project-name': 'IHIW',
                'version':'1.0.3'
            }
            root = ET.Element('hml')

            for k, v in root_dict.items():
                root.set(k, v)

                                        ### hmlid ###
            self.make_sub_element(root, 'hmlid',
                             {'root': 'tbd',
                              'extension': 'tbd'})

                                    ### reporting-center ###

            self.make_sub_element(root, 'reporting-center',
                             {'reporting-center-id': self.reporting_center,
                              'reporting-center-context': 'NMDP'})

                                        ### sample ###

            # a sample node will be created for each row (MRN + typing data) in the provided CSV

            # fill in any NA typing dates with a default typing date of 2008-08-08, since it is required
            geno_df['typing_date'] = geno_df['typing_date'].fillna('2008-08-08')
            # fill in any NA allele-versions with a default version of 3.63.0
            geno_df['imgthla_db_version'] = geno_df['imgthla_db_version'].fillna('3.63.0')
            hla_cols = geno_df.columns[geno_df.columns.str.startswith('hla')]

            for row in geno_df.itertuples(index=False):

                # get center code from associated lab code during IHIW login
                sample_attributes = {
                    'id': str(row.identifier),
                    'center-code': self.reporting_center
                }

                sample = self.make_sub_element(root, 'sample',
                                          sample_attributes)

                                        ### sample:typing ###

                # a typing node will be created for each typed HLA locus

                # retrieve HLA columns that have typed data - a typing element needs to be created per typed HLA locus
                typed_hla = [col for col in hla_cols if pd.notna(getattr(row, col))]

                typing_attributes = {
                    'gene-family': 'HLA',
                    'date': row.typing_date
                }

                                ### sample:typing:allele-assignment ###

                allele_assignment_attributes = {
                    'date': row.typing_date,
                    'allele-db': 'IMGT/HLA',
                    'allele-version': row.imgthla_db_version
                }

                for hla_col in typed_hla:

                    typing = self.make_sub_element(sample, 'typing', typing_attributes)

                    self.make_sub_element(typing, 'allele-assignment', allele_assignment_attributes,
                                                         {'glstring': getattr(row, hla_col)})

                                        ### sample:typing:typing-method ###

                    self.make_sub_element(typing, 'typing-method', None, {row.typing_method: ''})

            self.write_hml(root)

        except Exception as e:
            print('CSV to HML conversion failed due to the following exception: {}'.format(e))


    def write_hml(self, root):

        lxml_root = etree.fromstring(ET.tostring(root))
        pretty_xml = etree.tostring(lxml_root, pretty_print=True, encoding='utf-8', xml_declaration=True).decode('utf-8')

        out_filename = self.input_csv.replace('csv', 'hml')

        print('HML filename: {}'.format(out_filename))

        with open(out_filename, "w", encoding="utf-8") as f:
            f.write(pretty_xml)

    # function for creating subelements and sub subelements if the node
    # only contains text
    def make_sub_element(self, parent, tag, attributes=None, sse=None):

        se = ET.SubElement(parent, tag)

        # add attributes if provided
        if attributes is not None:
            [se.set(k, v) for k, v in attributes.items()]

        if sse is None:
            return se

        else:
            for k, v in sse.items():
                sse = ET.SubElement(se, k)
                sse.text = v

            return se

    # replace input typing method with appropriate node name
    def modify_typing_method(self, df):

        # remove white space and make typing methods all caps
        df['typing_method'] = df['typing_method'].str.strip().str.upper()

        self.check_typing_methods(df)

        for k, v in self.typing_methods_dict.items():
            df['typing_method'] = df['typing_method'].replace(k, v)

        return df

    # function to check if input typing methods are valid
    def check_typing_methods(self, df):

        tm_error = df[~df['typing_method'].isin(self.typing_methods_dict)]

        if not tm_error.empty:
            error_rows = [str(row + 2) for row in tm_error.index]

            raise Exception("The following rows have a typing method not accommodated by the converter: {}."
                            " Accepted typing methods are 'NGS', 'SSO', and 'RT-PCR'.".format(', '.join(error_rows)))

    # function to check if any rows are missing typing method
    def check_missing_rows(self, df):

        if all(df['typing_method'].isna()):
            raise Exception("The `typing_method` column was not specified for any rows in the provided typing data."
                            " Please specify the typing method used in the input data.")

        if any(df['typing_method'].isna()):
            missing_typing_method = df[df['typing_method'].isna()].index

            # readjust row indices to match input csv (header starts at 1 when DF is read in, and pandas DF starts at 0,
            # so need to add 2 to each row missing typing method
            missing_rows = [str(row + 2) for row in missing_typing_method]

            raise Exception("The following rows are missing an entry in the 'typing_method' column: {}. "
                            "Please add the typing method for these rows.".format( ', '.join(missing_rows)))

    def check_missing_columns(self, df):

        required_columns = ['identifier', 'typing_date', 'imgthla_db_version', 'typing_method', 'hla_a', 'hla_b',
                            'hla_c',
                            'hla_dpa1', 'hla_dpb1', 'hla_dqa1', 'hla_dqb1', 'hla_drb1', 'hla_drb3', 'hla_drb4',
                            'hla_drb5']

        col_check = np.setdiff1d(required_columns, df.columns)

        if col_check.size != 0:
            raise Exception('The following required columns are missing from the input dataset: {}. Please modify the dataset so it matches the expected input format.'.format(
                    ', '.join(col_check)))

def parseArgs():
    parser = argparse.ArgumentParser()
    parser.add_argument("-c", "--csv", help="CSV file to convert to HML", type=str, required=True)
    parser.add_argument("-r", "--reporting", help="Reporting Center", type=str, required=True)

    return parser.parse_args()

if __name__ == '__main__':

    args = parseArgs()
    csv_file = args.csv
    reporting_center = args.reporting

    # ST_genotype_data_missingtypingmethod_some.csv
    # ST_genotype_data_small.csv

    #csv_file = 'ST_genotype_data_small.csv'
    #reporting_center = 'test-lab'
    hml_converter = CSVtoHMLConverter(input_csv=csv_file, reporting_center = reporting_center)
    hml_converter.convert_csv_to_hml()