#!/usr/bin/env python

import requests
import argparse
import re
import sys
import json
import time

REQUEST_TIMEOUT = (10, 60)
MAX_ATTEMPTS = 3
RETRY_STATUSES = {429, 500, 502, 503, 504}


def fetch_accessions(api_url):
    for attempt in range(MAX_ATTEMPTS):
        response = None
        try:
            with requests.get(api_url, timeout=REQUEST_TIMEOUT) as response:
                response.raise_for_status()
                return response.json()
        except requests.exceptions.RequestException as error:
            retryable = isinstance(error, (
                requests.exceptions.ConnectionError, requests.exceptions.Timeout
            )) or (response is not None and response.status_code in RETRY_STATUSES)
            if not retryable or attempt == MAX_ATTEMPTS - 1:
                raise
            # Do not retry earlier than the server permits.
            if response is not None and response.headers.get("Retry-After"):
                raise
        time.sleep(2 ** attempt)


def validate_response(data):
    if not isinstance(data, dict):
        raise ValueError("expected an object keyed by OSD accession")
    for osd_id, record in data.items():
        if not isinstance(osd_id, str) or not re.fullmatch(r'OSD-[0-9]+', osd_id):
            raise ValueError(f"invalid dataset key: {osd_id!r}")
        if not isinstance(record, dict):
            raise ValueError(f"{osd_id}: expected a dataset object")
        metadata = record.get("metadata", {})
        if not isinstance(metadata, dict):
            raise ValueError(f"{osd_id}: expected a metadata object")
        if "accession" in metadata and metadata["accession"] != osd_id:
            raise ValueError(f"{osd_id}: metadata accession does not match dataset key")
        identifiers = metadata.get("identifiers", [])
        if not isinstance(identifiers, (str, list)) or (
            isinstance(identifiers, list) and not all(isinstance(x, str) for x in identifiers)
        ):
            raise ValueError(f"{osd_id}: identifiers must be a string or list of strings")


def get_osd_and_glds(accession, api_url):
    if not re.fullmatch(r'(?:OSD|GLDS)-[0-9]+', accession):
        print("Invalid accession format. Please use 'OSD-###' or 'GLDS-###'.", file=sys.stderr)
        sys.exit(1)
    try:
        data = fetch_accessions(api_url)
    except requests.exceptions.JSONDecodeError:
        print("Error decoding JSON response from API", file=sys.stderr)
        sys.exit(1)
    except requests.exceptions.RequestException as error:
        print(f"Error fetching data from API: {error}", file=sys.stderr)
        sys.exit(1)
    except json.JSONDecodeError:
        print("Error decoding JSON response from API", file=sys.stderr)
        sys.exit(1)
    try:
        validate_response(data)
    except ValueError as error:
        print(f"Invalid accession API response: {error}", file=sys.stderr)
        sys.exit(1)

    osd_accession = None
    glds_accessions = []

    # Check if the accession is OSD or GLDS
    if accession.startswith('OSD-'):
        osd_accession = accession
        
        # Find this OSD in the data
        # Search in wildcard endpoint results
        for osd_id, osd_data in data.items():
            if osd_id == accession:
                metadata = osd_data.get("metadata", {})
                identifiers = metadata.get("identifiers", [])
                # Normalize to list to handle single and multiple entries the same way
                if isinstance(identifiers, str):
                    identifiers = [identifiers]
                elif not isinstance(identifiers, list):
                    identifiers = []

                glds_accessions = [
                    x for x in identifiers
                    if isinstance(x, str) and x.startswith("GLDS-")
                ]
                break
    
    elif accession.startswith('GLDS-'):
        glds_accessions = [accession]
        
        # Reject conflicting mappings instead of selecting by response order.
        matches = []
        for osd_id, osd_data in data.items():
            metadata = osd_data.get("metadata", {})
            identifiers = metadata.get("identifiers", "")
            if accession in re.findall(r'\bGLDS-\d+\b', identifiers) if isinstance(identifiers, str) else accession in identifiers:
                if "accession" not in metadata:
                    print(f"Invalid accession API response: {osd_id}: missing metadata accession", file=sys.stderr)
                    sys.exit(1)
                matches.append(osd_id)
        if len(matches) > 1:
            print(f"Ambiguous accession {accession}: matches {', '.join(sorted(matches))}", file=sys.stderr)
            sys.exit(1)
        if matches:
            osd_accession = matches[0]

    if not osd_accession or not glds_accessions:
        print(f"No data found for {accession}", file=sys.stderr)
        sys.exit(1)

    return osd_accession, glds_accessions

def main():
    parser = argparse.ArgumentParser(description="Retrieve OSD and GLDS accessions.")
    parser.add_argument('--accession', required=True, help="Accession in the format 'OSD-###' or 'GLDS-###'")
    parser.add_argument('--api_url', required=True, help="OSDR API URL")
    args = parser.parse_args()

    osd_accession, glds_accessions = get_osd_and_glds(args.accession, args.api_url)

    # Output the results in a way that Nextflow can capture
    print(f"{osd_accession}")
    print(f"{','.join(glds_accessions)}")

if __name__ == "__main__":
    main()