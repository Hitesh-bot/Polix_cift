import os, urllib
from slack_sdk import WebClient
import numpy as np
import datetime
import time
from astropy.time import Time, TimeDelta
from watchdog.observers import Observer
from watchdog.events import FileSystemEventHandler
from slack_sdk.errors import SlackApiError
from twilio.rest import Client

def astrosat_to_isot(time):
	time0 = '2010-01-01T00:00:00'
	t0 = Time(time0,format='isot',scale='utc')
	time = float(time)
	dt = TimeDelta(time, format='sec')
	t = t0 + dt
	return t.isot

slack_token = os.environ["SLACK_TOKEN"]
sc = WebClient(token = slack_token)

acc_sid = os.environ["TWILIO_ACCOUNT_SID"]
twilio_auth_token = os.environ["TWILIO_AUTH_TOKEN"]
twilio_client = Client(acc_sid, twilio_auth_token)
number_list = ["+919405971764", "+919504509670", "+917506693485"]
# twilio_number = "+14454475199"
twilio_number = "+13853558302"


def make_phone_call(number_list):
    url = 'https://handler.twilio.com/twiml/EH7c087bdba6b3cc291028a04517e63bf0'
    for number in number_list:
        twilio_client.calls.create(url=url, to=number, from_=twilio_number)

def message_cift(slackmessage, channel="#cift_candidates"):
    try:
        response = sc.chat_postMessage(
                                        channel=channel,
                                        text=slackmessage
                                        )
    except SlackApiError as e:
        assert e.response["Error"]

class Watcher:

    def __init__(self, directory="/home/czti/grb_search/interface/static/pdffiles/", handler=FileSystemEventHandler()):
        self.observer = Observer()
        self.handler = handler
        self.directory = directory

    def run(self):
        self.observer.schedule(
            self.handler, self.directory, recursive=True)
        self.observer.start()
        print("\nWatcher Running in {}/\n".format(self.directory))
        try:
            while True:
                time.sleep(1)
        except KeyboardInterrupt:
            self.observer.stop()
            self.observer.join()
            print("\nWatcher Terminated\n")
            message_cift("I'm on a break right now ;)")

def triggers(stat_file):
    try:
        with open(str(stat_file)) as f:
            c = f.readlines()
            if c[-1][:8] == "Notices:":
                triggers = c[-1][9:-1]
            else:
                triggers = "[]"
            return triggers, c[1][:-2]
    except:
        print('stats.txt file not found')
        return "[]", "No info"

class MyHandler(FileSystemEventHandler):

    def on_created(self, event):
        """ Send bulk plots on the slack channel once all the lcs have been generated"""
        global png_list, stat_file_name

        if event.is_directory:
            png_list = []
            print("New event directory created:", os.path.basename(event.src_path))
            astro_time = os.path.basename(event.src_path)[1:]
            message_cift("New superevent- http://10.112.106.40:5000/inspect_" + os.path.basename(event.src_path))
            message_cift("UTC time: " + astrosat_to_isot(astro_time))
            time.sleep(1)
            return None
        
        elif event.event_type == "created":
            print(event.src_path, os.path.basename(event.src_path), event.event_type)
            file_name = event.src_path
            channel_id = "#cift_candidates"
            try:
                if os.path.basename(event.src_path)[-3:] == "txt":
                    stat_file_name = event.src_path
                elif os.path.basename(event.src_path)[-3:] == "png":
                    png_list.append(event.src_path)
                elif os.path.basename(event.src_path)[-3:] == "csv":
                    message="LC Plots:"
                    for file in png_list:
                        upload=sc.files_upload(file=file,filename=file)
                        message=message+"<"+upload['file']['permalink']+"| >"
                    outP = sc.chat_postMessage(
                        channel=channel_id, text=message)

                    time.sleep(5)

                    """Read the stats.txt file in /home/czti/grb_search/interface/static/pdffiles/* to print the distance to and from SAA"""
                    saa_dist = triggers(stat_file_name)[1]
                    message_cift(saa_dist)
                    print( "SAA dist: ", saa_dist)

                    """Read the stats.txt file check for coincident notices"""
                    notice_event = triggers(stat_file_name)[0]
                    print( "Triggers", notice_event)
                    """Make phone calls if a coincident trigger is found"""
                    if len(notice_event.split()) != 1:
                        message_cift(f"<!channel> We have a coincident trigger: {notice_event}! Get to work")
                        make_phone_call(number_list)
                    else:
                        message_cift('No coincident notices found :(')
                    message_cift("-------------------------------------------------------------------------------------")

            except SlackApiError as e:
                print("Error uploading file: {}".format(e))

if __name__ == '__main__':
    w = Watcher("/home/czti/grb_search/interface/static/pdffiles/", MyHandler())
    w.run()
    message_cift("Greetings, kids. You may rest now - I am back and will keep an eye on CIFT candidates!")